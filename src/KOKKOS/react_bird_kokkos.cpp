/* ----------------------------------------------------------------------
   SPARTA - Stochastic PArallel Rarefied-gas Time-accurate Analyzer
   http://sparta.github.io
   Steve Plimpton, sjplimp@gmail.com, Michael Gallis, magalli@sandia.gov
   Sandia National Laboratories

   Copyright (2014) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level SPARTA directory.
------------------------------------------------------------------------- */

#include "math.h"
#include "string.h"
#include "stdlib.h"
#include "react_bird_kokkos.h"
#include "input.h"
#include "collide.h"
#include "update.h"
#include "particle.h"
#include <string>
#include "comm.h"
#include "modify.h"
#include "fix.h"
#include "fix_ambipolar.h"
#include "random_xoshiro.h"
#include "math_const.h"
#include "memory.h"
#include "error.h"
#include "kokkos.h"
#include "memory_kokkos.h"

using namespace SPARTA_NS;
using namespace MathConst;

enum{DISSOCIATION,EXCHANGE,IONIZATION,RECOMBINATION};  // other react files
enum{ARRHENIUS,QUANTUM};                               // other react files

#define DELTALIST 16

/* ---------------------------------------------------------------------- */

ReactBirdKokkos::ReactBirdKokkos(SPARTA *sparta, int narg, char **arg) :
  ReactBird(sparta, narg, arg),
  rand_pool(12345 + comm->me
#ifdef SPARTA_KOKKOS_EXACT
            , sparta
#endif
            )
{
  delete [] tally_reactions;
  delete [] tally_reactions_all;
  memoryKK->create_kokkos(k_tally_reactions,tally_reactions,nlist,"react_bird:tally_reactions");
  memoryKK->create_kokkos(k_tally_reactions_all,tally_reactions_all,nlist,"react_bird:tally_reactions_all");
  d_tally_reactions = k_tally_reactions.view_device();

  d_prob_warn = DAT::t_int_scalar("react_bird:prob_warn");
  d_prob_big = DAT::t_int_scalar("react_bird:prob_big");
  prob_warn_flag = 0;
  prob_big_index = -1;

  random_backup = NULL;
}

/* ---------------------------------------------------------------------- */

ReactBirdKokkos::~ReactBirdKokkos()
{
  if (copy) return;

  tally_reactions = NULL;
  tally_reactions_all = NULL;

#ifdef SPARTA_KOKKOS_EXACT
  rand_pool.destroy();
  if (random_backup)
    delete random_backup;
#endif

  deallocate_views_of_views();
}

/* ---------------------------------------------------------------------- */

void ReactBirdKokkos::deallocate_views_of_views()
{
  // deallocate views of views in serial to prevent race conditions

  int nspecies = k_reactions.view_host().extent(0);
  for (int i = 0; i < nspecies; i++) {
    for (int j = 0; j < nspecies; j++) {
      if (d_reactions.data()) {
        k_reactions.view_host()(i,j).d_list = {};
        k_reactions.view_host()(i,j).d_sp2recomb = {};
      }
    }
  }
}

/* ---------------------------------------------------------------------- */

void ReactBirdKokkos::init()
{
  ReactBird::init();

  // ReactBird::init() only zeroes the host tallies

  Kokkos::deep_copy(d_tally_reactions,0);

  // warn once per run about an invalid reaction probability

  Kokkos::deep_copy(d_prob_warn,0);
  Kokkos::deep_copy(d_prob_big,0);
  prob_warn_flag = 0;
  prob_big_index = -1;

  deallocate_views_of_views();

  // copy data into device views

  d_rlist = t_reaction_1d("react/bird:rlist",maxlist);
  auto h_rlist = Kokkos::create_mirror_view(d_rlist);
  for (int i = 0; i < maxlist; i++) {
    h_rlist[i].active = rlist[i].active;
    h_rlist[i].initflag = rlist[i].initflag;
    h_rlist[i].type = rlist[i].type;
    h_rlist[i].style = rlist[i].style;
    h_rlist[i].ncoeff = rlist[i].ncoeff;
    h_rlist[i].nreactant = rlist[i].nreactant;
    h_rlist[i].nproduct = rlist[i].nproduct;
    for (int j = 0; j < MAXREACTANT; j++)
      h_rlist[i].d_reactants[j] = rlist[i].reactants[j];
    for (int j = 0; j < MAXPRODUCT; j++)
      h_rlist[i].d_products[j] = rlist[i].products[j];
    for (int j = 0; j < MAXCOEFF; j++)
      h_rlist[i].d_coeff[j] = rlist[i].coeff[j];
  }
  Kokkos::deep_copy(d_rlist,h_rlist);

  int nspecies = particle->nspecies;
  // Doesn't work with deep_copy instead of k_reactions DualView, not sure why
  k_reactions = tdual_reactionIJ_2d("react/bird:reactions",nspecies,nspecies);
  for (int i = 0; i < nspecies; i++) {
    for (int j = 0; j < nspecies; j++) {
      const int n = reactions[i][j].n;
      k_reactions.view_host()(i,j).n = n;

      k_reactions.view_host()(i,j).d_list = DAT::t_int_1d("react/bird:list",n);
      auto h_list = Kokkos::create_mirror_view(k_reactions.view_host()(i,j).d_list);
      for (int k = 0; k < n; k++)
        h_list(k) = reactions[i][j].list[k];
      Kokkos::deep_copy(k_reactions.view_host()(i,j).d_list,h_list);

      if (!recombflag || !reactions[i][j].sp2recomb) continue;

      k_reactions.view_host()(i,j).d_sp2recomb = DAT::t_int_1d("react/bird:sp2recomb",nspecies);
      auto h_sp2recomb = Kokkos::create_mirror_view(k_reactions.view_host()(i,j).d_sp2recomb);
      for (int k = 0; k < nspecies; k++)
        h_sp2recomb(k) = reactions[i][j].sp2recomb[k];
      Kokkos::deep_copy(k_reactions.view_host()(i,j).d_sp2recomb,h_sp2recomb);
    }
  }
  k_reactions.modify_host();
  k_reactions.sync_device();
  d_reactions = k_reactions.view_device();

#ifndef SPARTA_KOKKOS_EXACT
  rand_pool = decltype(rand_pool)(kokkos_rand_pool_seed(random,comm->me));
#else
  rand_pool.init(random);
#endif
}

/* ----------------------------------------------------------------------
   return tally associated with a reaction
------------------------------------------------------------------------- */

double ReactBirdKokkos::extract_tally(int m)
{
  if (!tally_flag) {
    tally_flag = 1;

    if (sparta->kokkos->gpu_aware_flag) {
      MPI_Allreduce(d_tally_reactions.data(),k_tally_reactions_all.view_device().data(),nlist,
                    MPI_SPARTA_BIGINT,MPI_SUM,world);
      k_tally_reactions_all.modify_device();
      k_tally_reactions_all.sync_host();
    } else {
      k_tally_reactions.modify_device();
      k_tally_reactions.sync_host();
      MPI_Allreduce(k_tally_reactions.view_host().data(),k_tally_reactions_all.view_host().data(),nlist,
                    MPI_SPARTA_BIGINT,MPI_SUM,world);
    }

  }

  return 1.0*tally_reactions_all[m];
};

/* ---------------------------------------------------------------------- */

void ReactBirdKokkos::check_prob_warn(int flag, int bigvalue)
{
  // only record it here, end_of_run() warns once over all procs,
  //   same as ReactTCE::end_of_run()
  // bigvalue = nlist - lowest flagged reaction index, 0 if none

  prob_warn_flag |= flag;
  if (bigvalue > 0) {
    int index = nlist - bigvalue;
    if (prob_big_index < 0 || index < prob_big_index) prob_big_index = index;
  }
}

/* ----------------------------------------------------------------------
   warn once, over all procs, if any invalid TCE reaction probability
     occurred during the run, same text as ReactTCE::end_of_run()
   names the lowest flagged reaction index over all procs
   called by Finish on all procs at the end of each run
------------------------------------------------------------------------- */

void ReactBirdKokkos::end_of_run()
{
  int flagall;
  MPI_Allreduce(&prob_warn_flag,&flagall,1,MPI_INT,MPI_BOR,world);

  // report the lowest-index reaction flagged by any proc

  int mine = (prob_big_index >= 0) ? prob_big_index : nlist;
  int bigindex;
  MPI_Allreduce(&mine,&bigindex,1,MPI_INT,MPI_MIN,world);

  if (comm->me == 0) {
    if (flagall & 1)
      error->warning(FLERR,"Negative TCE reaction probability occurred "
                     "during this run, check reaction file coefficients");
    if (flagall & 2) {
      std::string mesg = "TCE reaction probability exceeded 1.0 "
        "during this run";
      if (bigindex < nlist)
        mesg += ", e.g. at reaction " + std::string(rlist[bigindex].id);
      mesg += ": the Arrhenius rates exceed the collision rate at some "
        "collision energies, where the reactions of those reactants are "
        "under-sampled in proportion to their probabilities; this is "
        "independent of timestep and fnum";
      error->warning(FLERR,mesg.c_str());
    }
  }

  prob_warn_flag = 0;
  prob_big_index = -1;
}

/* ---------------------------------------------------------------------- */

void ReactBirdKokkos::backup()
{
  d_tally_reactions_backup = decltype(d_tally_reactions)(Kokkos::view_alloc("react_bird:tally_reactions_backup",Kokkos::WithoutInitializing),d_tally_reactions.extent(0));

  Kokkos::deep_copy(d_tally_reactions_backup,d_tally_reactions);

#ifdef SPARTA_KOKKOS_EXACT
  if (!random_backup)
    random_backup = new RanXoshiro(12345 + comm->me);
  memcpy(random_backup,random,sizeof(RanXoshiro));
#endif

}

/* ---------------------------------------------------------------------- */

void ReactBirdKokkos::restore()
{
  Kokkos::deep_copy(d_tally_reactions,d_tally_reactions_backup);

#ifdef SPARTA_KOKKOS_EXACT
  memcpy(random,random_backup,sizeof(RanXoshiro));
#endif

  d_tally_reactions_backup = {};
}
