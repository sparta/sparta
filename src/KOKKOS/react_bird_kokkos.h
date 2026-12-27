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

#ifndef SPARTA_REACT_BIRD_KOKKOS_H
#define SPARTA_REACT_BIRD_KOKKOS_H

#include "react_bird.h"
#include "kokkos_type.h"
#include "Kokkos_Random.hpp"
#include "rand_pool_wrap.h"

#define MAXREACTANT 2
#define MAXPRODUCT 3
#define MAXCOEFF 7               // 5 in file, extra for pre-computation

namespace SPARTA_NS {

class ReactBirdKokkos : public ReactBird {
 public:
  ReactBirdKokkos(class SPARTA *, int, char **);
  ReactBirdKokkos(class SPARTA* sparta) : ReactBird(sparta),
                                          rand_pool(1
#ifdef SPARTA_KOKKOS_EXACT
                                          , sparta
#endif
                                          ) {random_backup = NULL; copy = 1;}
  virtual ~ReactBirdKokkos();
  virtual void init();
  virtual int attempt(Particle::OnePart *, Particle::OnePart *,
                      double, double, double, double &, int &) = 0;
  double extract_tally(int);
  void backup();
  void restore();
  void check_prob_warn(int, int);
  virtual void end_of_run();

  // device flag set by attempt_kk() for an invalid summed react_prob
  //   bit 1 = negative, bit 2 = greater than 1
  // CollideVSSKokkos::init() aliases it to a slot of its per-pass scalars
  //   and passes the read-back value to check_prob_warn() each step
  // prob_warn_flag accumulates the flags, end_of_run() warns once per run
  // d_prob_big = nlist - (lowest reaction index with a probability > 1,
  //   or at which the pair's summed probability exceeded 1), 0 if none,
  //   set with atomic_max, aliased and read back the same way,
  //   prob_big_index accumulates the lowest index

  DAT::t_int_scalar d_prob_warn;
  DAT::t_int_scalar d_prob_big;
  int prob_warn_flag;
  int prob_big_index;

  // tallies for reactions

  DAT::tdual_bigint_1d k_tally_reactions;
  DAT::t_bigint_1d d_tally_reactions;
  DAT::tdual_bigint_1d k_tally_reactions_all;
  DAT::t_bigint_1d d_tally_reactions_backup;

  struct OneReactionKokkos {
    int active;                    // 1 if reaction is active
    int initflag;                  // 1 if reaction params have been init
    int type;                      // reaction type = DISSOCIATION, etc
    int style;                     // reaction style = ARRHENIUS, etc
    int ncoeff;                    // # of numerical coeffs
    int nreactant,nproduct;        // # of reactants and products
    int d_reactants[MAXREACTANT],d_products[MAXPRODUCT];      // species indices of reactants/products
    double d_coeff[MAXCOEFF];                 // numerical coeffs for reaction
  };

  // all reactions a pair of reactant species is part of

  struct ReactionIJKokkos {
    DAT::t_int_1d d_list;       // N-length list of rlist indices
                     //   for reactions defined for this IJ pair,
                     //   just a ptr into sub-section of long list_ij vector
                     //   for all pairs
    DAT::t_int_1d d_sp2recomb;  // Nspecies-length list of rlist indices
                     //   for recomb reactions defined for this IJ pair,
                     //   one index for all 3rd particle species,
                     //   just a ptr into sub-section of long sp2recomb_ij
                     //   vector for all pairs which have recomb reactions
    int n;           // # of reactions in list
  };

 protected:

  typedef Kokkos::
    DualView<OneReactionKokkos*, DeviceType::array_layout, DeviceType> tdual_reaction_1d;
  typedef tdual_reaction_1d::t_dev t_reaction_1d;
  typedef tdual_reaction_1d::t_host t_host_reaction_1d;

  tdual_reaction_1d k_rlist; // list of all reactions read from file
  t_reaction_1d d_rlist;

  typedef Kokkos::
    DualView<ReactionIJKokkos**, DeviceType::array_layout, DeviceType> tdual_reactionIJ_2d;
  typedef tdual_reactionIJ_2d::t_dev t_reactionIJ_2d;
  typedef tdual_reactionIJ_2d::t_host t_host_reactionIJ_2d;

  tdual_reactionIJ_2d k_reactions;     // reaction info for all IJ pairs of species
  t_reactionIJ_2d d_reactions;     // reaction info for all IJ pairs of species

  void deallocate_views_of_views();

  RanXoshiro* random_backup;

 public:
#ifndef SPARTA_KOKKOS_EXACT
  Kokkos::Random_XorShift64_Pool<DeviceType> rand_pool;
  typedef typename Kokkos::Random_XorShift64_Pool<DeviceType>::generator_type rand_type;

  //Kokkos::Random_XorShift1024_Pool<DeviceType> rand_pool;
  //typedef typename Kokkos::Random_XorShift1024_Pool<DeviceType>::generator_type rand_type;
#else
  RandPoolWrap rand_pool;
  typedef RandWrap rand_type;
#endif

  // device version of ReactBird::rotational_share()

  KOKKOS_INLINE_FUNCTION
  double rotational_share_kk(double z, double ave_rotdof, double &u,
                             rand_type &rand_gen) const
  {
    if (z <= 0.0) return 0.0;
    if (z >= ave_rotdof) return z/ave_rotdof;
    const double b = ave_rotdof - z;
    if (z == 1.0) {
      if (u < 0.0) u = rand_gen.drand();
      return 1.0 - pow(u,1.0/b);
    }
    if (b == 1.0) {
      if (u < 0.0) u = rand_gen.drand();
      return pow(u,1.0/z);
    }
    return z/ave_rotdof;
  }
};

}

#endif

/* ERROR/WARNING messages:

*/
