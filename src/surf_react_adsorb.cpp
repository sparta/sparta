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

#include "mpi.h"
#include "math.h"
#include "ctype.h"
#include "stdio.h"
#include "stdlib.h"
#include "string.h"
#include "surf_react_adsorb.h"
#include "input.h"
#include "update.h"
#include "comm.h"
#include "surf.h"
#include "grid.h"
#include "domain.h"
#include "particle.h"
#include "collide.h"
#include "collide_vss.h"
#include "surf_collide.h"
#include "modify.h"
#include "style_surf_collide.h"
#include "compute_react_surf.h"
#include "random_mars.h"
#include "random_knuth.h"
#include "math_const.h"
#include "math_extra.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;
using namespace MathConst;

enum{INT,DOUBLE};                      // several files
enum{FACE,SURF};

#define DELTA_TALLY 1024
#define DELTA_PART 8                   // make this bigger once debugged

// GS chemistry

enum{DISSOCIATION,EXCHANGE,RECOMBINATION,AA,DA,LH1,LH3,CD,ER,CI};
enum{NOMODEL,SPECULAR,DIFFUSE,ADIABATIC,CLL,TD,IMPULSIVE,MAXMODELS};

#define TAU_PENDING -1.0e300    // PS clock to restart at next positive rate

#define MAXREACTANT_GS 5
#define MAXPRODUCT_GS 5
#define MAXCOEFF_GS 4

// PS chemistry

enum{DS,LH2,LH4,SB};
//enum{GRID,LINE,TRI};
enum{XLO,XHI,YLO,YHI,ZLO,ZHI,INTERIOR};         // same as Domain

#define MAXREACTANT_PS 4
#define MAXPRODUCT_PS 4
#define MAXCOEFF_PS 3

// both kinds of chemistry

enum{GS,PS,GSPS};
enum{SIMPLE,ARRHENIUS};                       // type of reaction
enum{VIB_NONE,VIB_DISCRETE,VIB_SMOOTH};       // same as Collide
enum{PERIODIC,OUTFLOW,REFLECT,SURFACE,AXISYM};           // several files
enum{PKEEP,PINSERT,PDONE,PDISCARD,PENTRY,PEXIT,PSURF};   // several files

#define MAXLINE 1024
#define DELTALIST 10

// Syntax: surf_react ID adsorb (gs or ps or gs/ps) filename1 {filename2}
//                    Nsync (face or surf) Tsurf max_cover O CO CO_a CO_b ...

/* ---------------------------------------------------------------------- */

SurfReactAdsorb::SurfReactAdsorb(SPARTA *sparta, int narg, char **arg) :
  SurfReact(sparta, narg, arg)
{
  if (surf->implicit)
    error->all(FLERR,"Cannot use surf_react adsorb with implicit surfaces");

  me = comm->me;
  nprocs = comm->nprocs;
  distributed = surf->distributed;
  firstwarn_capacity = 1;

  // 1st arg: gas chemistry or surf chemistry or both

  if (narg < 3) error->all(FLERR,"Illegal surf_react adsorb command");

  gsflag = psflag = 0;
  if (strcmp(arg[2],"gs") == 0) gsflag = 1;
  else if (strcmp(arg[2],"ps") == 0) psflag = 1;
  else if (strcmp(arg[2],"gs/ps") == 0) gsflag = psflag = 1;
  else error->all(FLERR,"Illegal surf_react adsorb command");

  int iarg,gs_filearg,ps_filearg;

  if (gsflag && psflag) {
    gs_filearg = 3;
    ps_filearg = 4;
    iarg = 5;
    if (narg < 10) error->all(FLERR,"Illegal surf_react adsorb command");
  } else {
    if (gsflag) gs_filearg = 3;
    else if (psflag) ps_filearg = 3;
    iarg = 4;
    if (narg < 9) error->all(FLERR,"Illegal surf_react adsorb command");
  }

  if (strcmp(arg[iarg],"nsync") != 0)
    error->all(FLERR,"Illegal surf_react adsorb command");
  nsync = input->inumeric(FLERR,arg[iarg+1]);
  if (nsync < 1) error->all(FLERR,"Illegal surf_react adsorb command");

  if (strcmp(arg[iarg+2],"face") == 0) mode = FACE;
  else if (strcmp(arg[iarg+2],"surf") == 0) mode = SURF;
  else error->all(FLERR,"Illegal surf_react adsorb command");

  if (mode == SURF && surf->nsurf == 0)
    error->all(FLERR,"Cannot use surf_react adsorb when no surfs exist");

  twall = input->numeric(FLERR,arg[iarg+3]);
  max_cover = input->numeric(FLERR,arg[iarg+4]);

  // species_surf = list of surface species IDs

  iarg += 5;
  species_surf = new char*[narg-iarg];
  nspecies_surf = 0;

  while (iarg < narg) {
    int isp = particle->find_species(arg[iarg]);
    if (isp < 0) error->all(FLERR,"Surf_react adsorb species is not defined");
    int n = strlen(arg[iarg]) + 1;
    species_surf[nspecies_surf] = new char[n];
    strcpy(species_surf[nspecies_surf],arg[iarg]);
    nspecies_surf++;
    iarg++;
  }

  if (nspecies_surf == 0)
    error->all(FLERR,"Illegal surf_react adsorb command: "
               "at least one surface species is required");

  // initialize reaction data structs

  nlist_gs = maxlist_gs = 0;
  rlist_gs = NULL;
  reactions_gs = NULL;
  indices_gs = NULL;
  prob_value = NULL;

  nlist_ps = maxlist_ps = 0;
  rlist_ps = NULL;
  reactions_ps_list = NULL;
  nactive_ps = 0;
  n_PS_react = 0;
  nu_react = NULL;
  nu_tau = NULL;
  rxn_occur = NULL;
  nu_last = NULL;
  cur_state = NULL;
  face_tau = NULL;
  tau = NULL;

  // initialize PS added particle data structs

  mypart = NULL;
  allpart = NULL;
  maxmypart = maxallpart = 0;

  memory->create(recvcounts,comm->nprocs,"sr_adsorb:recvcounts");
  memory->create(displs,comm->nprocs,"sr_adsorb:displs");

  // list of surface collision models

  cmodels = new SurfCollide*[MAXMODELS];
  for (int i = 0; i < MAXMODELS; i++) cmodels[i] = NULL;

  // read the file defining GS and/or PS reactions

  if (gsflag) readfile_gs(arg[gs_filearg]);
  if (psflag) readfile_ps(arg[ps_filearg]);

  // reaction tally setup

  nlist = 0;
  if (gsflag) nlist += nlist_gs;
  if (psflag) nlist += nlist_ps;
  tally_single = new bigint[nlist];
  tally_total = new bigint[nlist];
  tally_single_all = new bigint[nlist];
  tally_total_all = new bigint[nlist];

  size_vector = 2 + 2*nlist;

  nsingle = ntotal = 0;

  // initialize RN generator

  random = new RanKnuth(update->ranmaster->uniform());
  double seed = update->ranmaster->uniform();
  random->reset(seed,me,100);

  // create and initialize per-face or custom per-surf attributes

  if (mode == FACE) create_per_face_state();
  if (mode == SURF) create_per_surf_state();

  // trigger one-time initialization of some custom per-surf values

  firstflag = 1;
}

/* ---------------------------------------------------------------------- */

SurfReactAdsorb::~SurfReactAdsorb()
{
  if (copy) return;

  delete random;

  // surface species

  for (int i = 0; i < nspecies_surf; i++) delete [] species_surf[i];
  delete [] species_surf;

  // GS chemistry

  if (gsflag) {
    for (int i = 0; i < maxlist_gs; i++) {
      for (int j = 0; j < rlist_gs[i].nreactant; j++) {
        delete [] rlist_gs[i].id_reactants[j];
        delete [] rlist_gs[i].state_reactants[j];
      }
      for (int j = 0; j < rlist_gs[i].nproduct; j++) {
        delete [] rlist_gs[i].id_products[j];
        delete [] rlist_gs[i].state_products[j];
      }
      delete [] rlist_gs[i].id;
      delete [] rlist_gs[i].id_reactants;
      delete [] rlist_gs[i].id_products;
      delete [] rlist_gs[i].state_reactants;
      delete [] rlist_gs[i].state_products;
      delete [] rlist_gs[i].part_reactants;
      delete [] rlist_gs[i].part_products;
      delete [] rlist_gs[i].stoich_reactants;
      delete [] rlist_gs[i].stoich_products;
      delete [] rlist_gs[i].reactants;
      delete [] rlist_gs[i].products;
      delete [] rlist_gs[i].reactants_ad_index;
      delete [] rlist_gs[i].products_ad_index;
      delete [] rlist_gs[i].coeff;
      delete [] rlist_gs[i].cmodel_ip_flags;
      delete [] rlist_gs[i].cmodel_ip_coeffs;
      delete [] rlist_gs[i].cmodel_jp_flags;
      delete [] rlist_gs[i].cmodel_jp_coeffs;
    }

    memory->destroy(rlist_gs);
    memory->destroy(reactions_gs);
    memory->destroy(indices_gs);
    memory->destroy(prob_value);
  }

  // PS chemistry

  if (psflag) {
    for (int i = 0; i < maxlist_ps; i++) {
      for (int j = 0; j < rlist_ps[i].nreactant; j++) {
        delete [] rlist_ps[i].id_reactants[j];
        delete [] rlist_ps[i].state_reactants[j];
      }
      for (int j = 0; j < rlist_ps[i].nproduct; j++) {
        delete [] rlist_ps[i].id_products[j];
        delete [] rlist_ps[i].state_products[j];
      }
      delete [] rlist_ps[i].id_reactants;
      delete [] rlist_ps[i].id_products;
      delete [] rlist_ps[i].state_reactants;
      delete [] rlist_ps[i].state_products;
      delete [] rlist_ps[i].part_reactants;
      delete [] rlist_ps[i].part_products;
      delete [] rlist_ps[i].stoich_reactants;
      delete [] rlist_ps[i].stoich_products;
      delete [] rlist_ps[i].reactants;
      delete [] rlist_ps[i].products;
      delete [] rlist_ps[i].reactants_ad_index;
      delete [] rlist_ps[i].products_ad_index;
      delete [] rlist_ps[i].coeff;
      delete [] rlist_ps[i].id;
      delete [] rlist_ps[i].cmodel_ip_flags;
      delete [] rlist_ps[i].cmodel_ip_coeffs;
      delete [] rlist_ps[i].cmodel_jp_flags;
      delete [] rlist_ps[i].cmodel_jp_coeffs;
    }
    memory->destroy(rlist_ps);
    memory->destroy(reactions_ps_list);
    memory->destroy(nu_react);
    memory->destroy(nu_tau);
    memory->destroy(rxn_occur);
    memory->destroy(nu_last);
    memory->destroy(cur_state);

    // added PS particles

    memory->sfree(mypart);
    memory->sfree(allpart);
  }

  // parallel comm

  memory->destroy(recvcounts);
  memory->destroy(displs);

  // surface collision models

  for (int i = 0; i < MAXMODELS; i++)  delete cmodels[i];
  delete [] cmodels;

  // deallocate per-face state data

  if (mode == FACE) {
    memory->destroy(face_species_state);
    memory->destroy(face_total_state);
    memory->destroy(face_area);
    memory->destroy(face_weight);
    if (psflag) memory->destroy(face_tau);
  }

  // delete custom per-surf state data owned by Surf class
  // this must be done exactly once
  // in case multiple surf react/adsorb instances are used

  total_state_index = surf->find_custom((char *) "nstick_total");
  if (mode == SURF && total_state_index != -1) {
    surf->remove_custom(total_state_index);
    species_state_index = surf->find_custom((char *) "nstick_species");
    surf->remove_custom(species_state_index);
    area_index = surf->find_custom((char *) "area");
    surf->remove_custom(area_index);
    weight_index = surf->find_custom((char *) "weight");
    surf->remove_custom(weight_index);
    // tau is only created in init(), so may not exist if no run was done

    if (psflag) {
      tau_index = surf->find_custom((char *) "tau");
      if (tau_index >= 0) surf->remove_custom(tau_index);
    }
  }

  // delete local face and per-surf data

  if (mode == FACE) {
    memory->destroy(face_species_delta);
    memory->destroy(face_sum_delta);
    memory->destroy(face_norm);
  }

  if (mode == SURF) {
    memory->destroy(surf_species_delta);
    memory->destroy(mark);
    memory->destroy(tally2surf);
    memory->destroy(incollate);
    memory->destroy(outcollate);
  }
}

/* ----------------------------------------------------------------------
   create and initialize per-face data structs
------------------------------------------------------------------------- */

void SurfReactAdsorb::create_per_face_state()
{
  // every proc allocates state

  nface = 2 * domain->dimension;
  memory->create(face_species_state,nface,nspecies_surf,"face_species_state");
  memory->create(face_total_state,nface,"face_total_state");
  memory->create(face_area,nface,"face_area");
  memory->create(face_weight,nface,"face_weight");

  // local delta and norm storage

  memory->create(face_species_delta,nface,nspecies_surf,"face_species_delta");
  memory->create(face_sum_delta,nface,nspecies_surf,"face_sum_delta");
  memory->create(face_norm,nface,3,"face_norm");

  // initialize 4 state quantities and face normals
  // initialize face_species_delta for first time

  for (int iface = 0; iface < nface; iface++) {
    face_total_state[iface] = 0;
    for (int isp = 0; isp < nspecies_surf; isp++) {
      face_species_state[iface][isp] = 0;
      face_species_delta[iface][isp] = 0;
    }

    face_norm[iface][0] = face_norm[iface][1] = face_norm[iface][2] = 0.0;
    if (domain->dimension == 2) {
      // axisymmetric: x faces are annuli, y faces are cylinders
      //   around the y = 0 axis, as in fix emit/face

      double *lo = domain->boxlo;
      double *hi = domain->boxhi;
      if (domain->axisymmetric) {
        if (iface < 2) face_area[iface] = MY_PI*(hi[1]*hi[1]-lo[1]*lo[1]);
        else if (iface == 2) face_area[iface] = 2.0*MY_PI*lo[1]*domain->prd[0];
        else if (iface == 3) face_area[iface] = 2.0*MY_PI*hi[1]*domain->prd[0];
      } else {
        if (iface < 2) face_area[iface] = domain->prd[1];
        else if (iface < 4) face_area[iface] = domain->prd[0];
      }
      if (iface == 0) face_norm[iface][0] = 1.0;
      else if (iface == 1) face_norm[iface][0] = -1.0;
      else if (iface == 2) face_norm[iface][1] = 1.0;
      else if (iface == 3) face_norm[iface][1] = -1.0;
    } else if (domain->dimension == 3) {
      if (iface < 2) face_area[iface] = domain->prd[1]*domain->prd[2];
      else if (iface < 4) face_area[iface] = domain->prd[0]*domain->prd[2];
      else if (iface < 6) face_area[iface] = domain->prd[0]*domain->prd[1];
      if (iface == 0) face_norm[iface][0] = 1.0;
      else if (iface == 1) face_norm[iface][0] = -1.0;
      else if (iface == 2) face_norm[iface][1] = 1.0;
      else if (iface == 3) face_norm[iface][1] = -1.0;
      else if (iface == 4) face_norm[iface][2] = 1.0;
      else if (iface == 5) face_norm[iface][2] = -1.0;
    }
    face_weight[iface] = 1.0;
  }

  // set ptrs used by react() and PS_react() to per-face data structs

  species_state = face_species_state;
  total_state = face_total_state;
  area = face_area;
  weight = face_weight;
  species_delta = face_species_delta;
}

/* ----------------------------------------------------------------------
   create and initialize custom per-surf-element data structs
------------------------------------------------------------------------- */

void SurfReactAdsorb::create_per_surf_state()
{
  // check if 4 custom attributes already exist
  //   due to multiple instances of SRA or restart file
  // else create per-surf vectors and array
  // error if only some of them exist
  // add_custom() initializes all state data to zero
  // add_custom() for tau is in init(), b/c nactive_ps is not yet known

  total_state_index = surf->find_custom((char *) "nstick_total");
  species_state_index = surf->find_custom((char *) "nstick_species");
  area_index = surf->find_custom((char *) "area");
  weight_index = surf->find_custom((char *) "weight");
  if (psflag) tau_index = -1;

  int flag = 0;
  if (total_state_index < 0) flag --;
  if (species_state_index < 0) flag --;
  if (area_index < 0) flag --;
  if (weight_index < 0) flag --;

  if (flag == -4) {
    total_state_index = surf->add_custom((char *) "nstick_total",INT,0);
    species_state_index = surf->add_custom((char *) "nstick_species",
                                           INT,nspecies_surf);
    area_index = surf->add_custom((char *) "area",DOUBLE,0);
    weight_index = surf->add_custom((char *) "weight",DOUBLE,0);

  } else if (flag < 0)
    error->all(FLERR,"Surf react/adsorb custom attribute(s) already exist");

  else if (surf->esize[species_state_index] != nspecies_surf)
    error->all(FLERR,"Surf react/adsorb custom attribute nstick_species "
               "has wrong number of surface species");

  // allocate and intialize surf_species_delta
  // stores changes in each nlocal+nghost surf due to reactions

  int nall = surf->nlocal + surf->nghost;
  memory->create(surf_species_delta,nall,nspecies_surf,
                 "react/adsorb:surf_species_delta");
  if (nall) memset(&surf_species_delta[0][0],0,
                   (bigint) nall*nspecies_surf*sizeof(int));

  species_delta = surf_species_delta;

  // allocate data structs user for periodic state update

  memory->create(mark,nall,"react/adsorb:mark");
  memory->create(outcollate,surf->nown,nspecies_surf,"react/adsorb:outcollate");

  maxtally = 0;
  tally2surf = NULL;
  incollate = NULL;

  // clear mark vector

  if (nall) memset(mark,0,nall*sizeof(int));
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorb::init()
{
  SurfReact::init();

  // this_index = index of this instance of surf react/adsorb
  //              in Surf list of reaction models

  this_index = surf->find_react(id);

  if (!firstflag) return;
  firstflag = 0;

  // -------------------------
  // one-time operations
  // -------------------------

  // initialize GS and PS models
  // for PS, this sets nactive_ps

  if (gsflag) init_reactions_gs();
  if (psflag) init_reactions_ps();

  // create/initialze tau only for PS models
  // wait until now b/c need nactive_ps from init_reactions_ps()

  if (psflag) {
    if (mode == SURF && nactive_ps == 0)
      error->all(FLERR,"Surf_react adsorb: no PS reactions are active - "
                 "all species in a PS reaction must exist in the species list");
    if (mode == FACE) {
      nface = domain->dimension*2;
      memory->create(face_tau,nface,nactive_ps,"face_tau");
      for (int iface = 0; iface < nface; iface++) {
        for (int isp = 0; isp < nactive_ps; isp++)
          face_tau[iface][isp] = 0;
      }
      tau = face_tau;

    } else if (mode == SURF) {
      tau_index = surf->find_custom((char *) "tau");
      if (tau_index < 0)
        tau_index = surf->add_custom((char *) "tau",DOUBLE,nactive_ps);
      else if (surf->esize[tau_index] != nactive_ps)
        error->all(FLERR,"Surf react/adsorb custom attribute tau "
                   "has wrong number of PS reactions");
      tau = surf->edarray[surf->ewhich[tau_index]];
    }
  }

  // one-time initialize of custom per-surf attributes for area and weight
  // counts were initialized to zero by Surf class when custom vecs/arrays added
  // only set for surf elements assigned to this command ID
  // b/c there may be multiple instances of this command, each for different surfs
  // cannot do until now b/c surf->sr[isr] not set until run is performed

  if (mode == FACE) return;

  Surf::Line *lines = surf->lines;
  Surf::Tri *tris = surf->tris;
  Surf::Line *mylines = surf->mylines;
  Surf::Tri *mytris = surf->mytris;
  int nslocal = surf->nlocal;
  int nsown = surf->nown;

  area = surf->edvec[surf->ewhich[area_index]];
  weight = surf->edvec[surf->ewhich[weight_index]];

  int isr;

  if (!distributed) {
    if (domain->dimension == 2) {
      int m = 0;
      for (int isurf = me; isurf < nslocal; isurf += nprocs) {
        isr = lines[isurf].isr;
        if (isr >= 0 && surf->sr[isr] == this) {
          if (domain->axisymmetric) area[m] = surf->axi_line_size(&lines[isurf]);
          else area[m] = surf->line_size(&lines[isurf]);
          weight[m] = 1.0;
        }
        m++;
      }
    } else {
      double tmp;
      int m = 0;
      for (int isurf = me; isurf < nslocal; isurf += nprocs) {
        isr = tris[isurf].isr;
        if (isr >= 0 && surf->sr[isr] == this) {
          area[m] = surf->tri_size(&tris[isurf],tmp);
          weight[m] = 1.0;
        }
        m++;
      }
    }

  } else if (distributed) {
    if (domain->dimension == 2) {
      for (int isurf = 0; isurf < nsown; isurf++) {
        isr = mylines[isurf].isr;
        if (isr < 0 || surf->sr[isr] != this) continue;
        if (domain->axisymmetric)
          area[isurf] = surf->axi_line_size(&mylines[isurf]);
        else area[isurf] = surf->line_size(&mylines[isurf]);
        weight[isurf] = 1.0;
      }
    } else {
      double tmp;
      for (int isurf = 0; isurf < nsown; isurf++) {
        isr = mytris[isurf].isr;
        if (isr < 0 || surf->sr[isr] != this) continue;
        area[isurf] = surf->tri_size(&mytris[isurf],tmp);
        weight[isurf] = 1.0;
      }
    }
  }

  // spread custom vec/array values to nlocal+nghost lines/tris
  // one-time operation for static area, weight, tau unless grid changes
  // dynamic total_state and species_state are periodically updated

  if (mode == SURF) {
    surf->spread_custom(total_state_index);
    surf->spread_custom(species_state_index);
    surf->spread_custom(area_index);
    surf->spread_custom(weight_index);
    if (psflag) surf->spread_custom(tau_index);

    total_state = surf->eivec_local[surf->ewhich[total_state_index]];
    species_state = surf->eiarray_local[surf->ewhich[species_state_index]];
    area = surf->edvec_local[surf->ewhich[area_index]];
    weight = surf->edvec_local[surf->ewhich[weight_index]];
    if (psflag) tau = surf->edarray_local[surf->ewhich[tau_index]];
  }

  // for distributed: setup list of unique surfs
  // unique = subset of local surfs
  // each owned surf in mylines/mytris has a single unique match in local/ghost

  if (distributed) surf->assign_unique();
}

/* ----------------------------------------------------------------------
   GS = gas/surface chemistry reactions
   select surface reaction to perform for particle with ptr IP on surface
   isurf < 0 for faces indexed from -1 to -6
   isurf >= 0 for surf element indexed from 0 to Nsurf-1
   norm = unit normal vector to face or line or tri
   ip = incident particle
   return 0 = no reaction
   return 1 = destroy reaction
   return 2 = create reaction
   if create, add particle and return ptr JP
------------------------------------------------------------------------- */

int SurfReactAdsorb::react(Particle::OnePart *&ip, int isurf, double *norm,
                           Particle::OnePart *&jp, int &velreset)
{
  // just return if GS model not defined

  if (!gsflag) return 0;

  // error checks

  if (isurf < 0 && mode == SURF)
    error->one(FLERR,"Surf_react adsorb surf used with box faces");
  if (isurf >= 0 && mode == FACE)
    error->one(FLERR,"Surf_react adsorb face used with surface elements");

  // convert face index from negative value to 0 to 5 inclusive

  if (mode == FACE) isurf = -(isurf+1);

  // n = # of possible reactions for particle IP

  int *list = reactions_gs[ip->ispecies].list;
  int n = reactions_gs[ip->ispecies].n;
  if (n == 0) return 0;

  double fnum = update->fnum;
  bigint maxstick = ceil(max_cover*area[isurf] / (fnum*weight[isurf]));
  double factor = fnum * weight[isurf] / area[isurf];
  double ms_inv = factor / max_cover;

  // loop over possible reactions for this species

  Particle::Species *species = particle->species;

  OneReaction_GS *r;
  double sum_prob = 0.0;
  double scatter_prob = 0.0, correction = 1.0;
  //int check_ads = 0, ads_index = -1;

  for (int i = 0; i < n; i++) {
    r = &rlist_gs[list[i]];

    int coeff_val = 1;
    if (r->style == ARRHENIUS) coeff_val = 3;

    switch (r->type) {
    case DISSOCIATION:
      {
        //prob_value[i] = r->coeff[0];
        prob_value[i] = r->k_react;
        break;
      }

    case EXCHANGE:
      {
        //prob_value[i] = r->coeff[0];
        prob_value[i] = r->k_react;
        break;
      }

    case RECOMBINATION:
      {
        //prob_value[i] = r->coeff[0];
        prob_value[i] = r->k_react;
        break;
      }

    case AA:
      {
        //check_ads = 1;
        //ads_index = i;

        // adsorption events accumulate in species_delta against the coverage
        //   stored at the last sync, so one Nsync window can fold in more
        //   adsorbate than the surf has sites for, i.e. total_state > maxstick
        // clamp the coverage at full: without it (1-surf_cover) is negative,
        //   so S_theta and prob_value are negative for a positive exponent
        //   and NaN for a non-integer one, sum_prob goes negative, and
        //   scatter_prob = 1-sum_prob > 1 scatters every later collision,
        //   silently killing all reactions on this surf for the rest of run
        // clamping leaves the theta < 1 case bit-for-bit unchanged, and the
        //   Kisliuk branches below already guard the same way

        double surf_cover = MIN(total_state[isurf] * ms_inv, 1.0);
        double S_theta = 0.0;

        if (r->kisliuk_flag)
        {
          double K_ads = r->kisliuk_coeff[0] * pow(twall,r->kisliuk_coeff[1]) *
          exp(-r->kisliuk_coeff[2]/twall);
          if (surf_cover < 1)
            S_theta = pow((1 - surf_cover) /
                          (1 - surf_cover +
                           K_ads*surf_cover),r->coeff[coeff_val]);
        }
        else
        {
          S_theta = pow((1-surf_cover),r->coeff[coeff_val]);
        }
        //scatter_prob = 1 - r->k_react*S_theta;
        //prob_value[i] = 1.0;
        prob_value[i] = r->k_react*S_theta;
        break;
      }

    case DA:
      {
        // coverage clamped at full, see AA above

        double surf_cover = MIN(total_state[isurf] * ms_inv, 1.0);
        double S_theta = 0.0;

        if (r->kisliuk_flag) {
          double K_ads = r->kisliuk_coeff[0] * pow(twall,r->kisliuk_coeff[1]) *
            exp(-r->kisliuk_coeff[2]/twall);
          if (surf_cover < 1)
            S_theta = pow((1 - surf_cover) /
                          (1 - surf_cover +
                           K_ads*surf_cover),r->coeff[coeff_val]);
        } else {
          S_theta = pow((1-surf_cover),r->coeff[coeff_val]);
        }

        prob_value[i] = r->k_react*S_theta;

        /*
        if (r->state_products[1][0] == 's') {
          double K_ads2 = r->coeff[6] * pow(twall,r->coeff[7]) *
            exp(-r->coeff[8]/twall);
          double S_ratio2 = (1 - surf_cover) /
               (1 - surf_cover + K_ads*surf_cover);
          prob_value[i] *= (S_ratio2);
        }
        */

        break;
      }

    case LH1:
      {
        // coverage clamped at full, see AA above

        double surf_cover = MIN(total_state[isurf] * ms_inv, 1.0);
        double S_theta = 0.0;

        if (r->kisliuk_flag) {
          double K_ads = r->kisliuk_coeff[0] * pow(twall,r->kisliuk_coeff[1]) *
            exp(-r->kisliuk_coeff[2]/twall);
          if (surf_cover < 1)
            S_theta = pow((1 - surf_cover) /
                          (1 - surf_cover +
                           K_ads*surf_cover),r->coeff[coeff_val]);
        } else {
          S_theta = pow((1-surf_cover),r->coeff[coeff_val]);
        }

        prob_value[i] = r->k_react*S_theta;
        break;
      }

    case LH3:
      {
        // coverage clamped at full, see AA above

        double surf_cover = MIN(total_state[isurf] * ms_inv, 1.0);
        double S_theta = 0.0;

        if (r->kisliuk_flag) {
          double K_ads = r->kisliuk_coeff[0] * pow(twall,r->kisliuk_coeff[1]) *
            exp(-r->kisliuk_coeff[2]/twall);
          if (surf_cover < 1)
            S_theta = pow((1 - surf_cover) /
                          (1 - surf_cover +
                           K_ads*surf_cover),r->coeff[coeff_val]);
        } else {
          S_theta = pow((1-surf_cover),r->coeff[coeff_val]);
        }

        prob_value[i] = r->k_react*S_theta;
        break;
      }

    case CD:
      {
        // coverage clamped at full, see AA above

        double surf_cover = MIN(total_state[isurf] * ms_inv, 1.0);
        double S_theta = 0.0;

        if (r->kisliuk_flag) {
          double K_ads = r->kisliuk_coeff[0] * pow(twall,r->kisliuk_coeff[1]) *
            exp(-r->kisliuk_coeff[2]/twall);
          if (surf_cover < 1)
            S_theta = pow((1 - surf_cover) /
                          (1 - surf_cover +
                           K_ads*surf_cover),r->coeff[coeff_val]);
        } else {
          S_theta = pow((1-surf_cover),r->coeff[coeff_val]);
        }

        prob_value[i] = r->k_react*S_theta;
        break;
      }

    case ER:
      {
        double dot = MathExtra::dot3(ip->v,norm);
        dot = 2.0;

        if (r->nreactant == 1) {

          // empty-site count clamped at zero for the same reason the
          //   coverage is clamped at full in AA above

          prob_value[i] = 2.0 * r->k_react *
            MAX(maxstick - total_state[isurf],(bigint) 0) * ms_inv /
            fabs(dot);
        } else {
          prob_value[i] = 2.0 * r->k_react / fabs(dot);
        }
        break;

      }

    case CI:
      {
        prob_value[i] = r->k_react;
        if (r->energy_flag) {
          double *v = ip->v;
          double dot = MathExtra::dot3(v,norm);
          double vmag_sq = MathExtra::lensq3(v);
          double E_i = 0.5 * species[ip->ispecies].mass * vmag_sq;
          double cos_theta = abs(dot) / sqrt(vmag_sq);
          prob_value[i] *= pow(E_i,r->energy_coeff[0]) *
          pow(cos_theta,r->energy_coeff[1]);
        }
        break;
      }

    /*
    case CI2:
      {
        double *v = ip->v;
        double dot = MathExtra::dot3(v,norm);
        double vmag_sq = MathExtra::lensq3(v);
        double E_i = 0.5 * species[ip->ispecies].mass * vmag_sq;
        double cos_theta = dot/sqrt(vmag_sq);
        prob_value[i] = r->k_react * pow(E_i,r->coeff[3]) *
          pow(cos_theta,r->coeff[4]);
        break;
      }
      */
    }

    for (int j = 1; j < r->nreactant; j++) {
      if (r->state_reactants[j][0] == 's') {
        if (r->part_reactants[j] == 0) {
          prob_value[i] *=
            stoich_pow(total_state[isurf],
                       r->stoich_reactants[j]) *
            pow(ms_inv,r->stoich_reactants[j]);
        } else {
          prob_value[i] *=
            stoich_pow(species_state[isurf][r->reactants_ad_index[j]],
                       r->stoich_reactants[j]) *
            pow(ms_inv,r->stoich_reactants[j]);
        }
      }
    }

    sum_prob += prob_value[i];
  }

  // NOTE: scatter_prob is always zero?
  /*
  if (check_ads) {
    if (sum_prob > (1-scatter_prob))
      correction = (1-scatter_prob) / sum_prob;
  } else if (sum_prob > 1.0) correction = 1.0/sum_prob;
  */

  if (sum_prob > 1.0) correction = 1.0/sum_prob;
  else scatter_prob = 1.0 - sum_prob;

  //if (sum_prob > (1.0-scatter_prob))
  //  correction = (1.0-scatter_prob) / sum_prob;

  // probablity to compare to reaction probability

  double react_prob = scatter_prob;
  double random_prob = random->uniform();

  if (react_prob > random_prob) return 0;
  else {
    // NOTE: at this point is it guaranteed a reaction will take place?

    if (mode == SURF) mark[isurf] = 1;

    // NOTE: why summing to previous react_prob?

    for (int i = 0; i < n; i++) {
      r = &rlist_gs[list[i]];
      react_prob += prob_value[i] * correction;
      if (react_prob <= random_prob) continue;

      // perform the reaction and return
      // if dissociation or CI2 performs a realloc:
      //   make copy of x,v, then repoint ip to new particles data struct

      nsingle++;
      tally_single[list[i]]++;

      for (int j = 0; j < r->nreactant; j++) {
        if (r->part_reactants[j] == 1) {
          switch(r->state_reactants[j][0]) {
          case 's':
            {
              species_delta[isurf][r->reactants_ad_index[j]] -=
                r->stoich_reactants[j];
              break;
            }

          case 'g': {}
          case 'b': {}
          }
        }
      }

      for (int j = 0; j < r->nproduct; j++) {
        if (r->part_products[j] == 1) {
          switch(r->state_products[j][0]) {
          case 's':
            {
              species_delta[isurf][r->products_ad_index[j]] +=
                r->stoich_products[j];
              break;
            }

          case 'g': {}
          case 'b': {}
          }
        }
      }

      // for each reaction, post-reaction velocities must be set
      // if NOMODEL:
      //   leave velreset = 0 (value passed by caller)
      //   SC instance associated with the surf/face sets vels after return
      // else:
      //   set velreset = 1
      //   SC style created when GS file was read does velocity reset

      switch (r->type) {

      case DISSOCIATION:
        {
          double x[3],v[3];
          ip->ispecies = r->products[0];
          int id = MAXSMALLINT*random->uniform();
          memcpy(x,ip->x,3*sizeof(double));
          memcpy(v,ip->v,3*sizeof(double));
          Particle::OnePart *particles = particle->particles;

          int jp_species;
          if (r->stoich_products[0] == 2) jp_species = r->products[0];
          else jp_species = r->products[1];

          int reallocflag =
            particle->add_particle(id,jp_species,ip->icell,x,v,0.0,0.0);
          if (reallocflag) ip = particle->particles + (ip - particles);
          jp = &particle->particles[particle->nlocal-1];
          return (list[i] + 1);
         break;
        }

      case EXCHANGE:
        {
          ip->ispecies = r->products[0];
          return (list[i] + 1);
          break;
        }

      case RECOMBINATION:
        {
          ip = NULL;
          return (list[i] + 1);
          break;
        }

      case AA:
        {
          ip = NULL;
          return (list[i] + 1);
          break;
        }

      case DA:
        {
          if (r->nprod_g == 0) ip = NULL;
          else {
            int n = 1;
            for (int j = 1; j < r->nproduct; j++) {
              if (r->state_products[j][0] == 'g') {
                if (n == 1) {
                  n++;
                  ip->ispecies = r->products[j];
                  if (r->cmodel_ip != NOMODEL)
                    cmodels[r->cmodel_ip]->
                      wrapper(ip,norm,r->cmodel_ip_flags,r->cmodel_ip_coeffs);

                  if (r->stoich_products[j] == 2) {
                    double x[3],v[3];
                    memcpy(x,ip->x,3*sizeof(double));
                    memcpy(v,ip->v,3*sizeof(double));

                    int id = MAXSMALLINT*random->uniform();
                    Particle::OnePart *particles = particle->particles;

                    int reallocflag =
                      particle->add_particle(id,r->products[j],ip->icell,
                                             x,v,0.0,0.0);
                    if (reallocflag) ip = particle->particles + (ip - particles);
                    jp = &particle->particles[particle->nlocal-1];

                    if (r->cmodel_ip != NOMODEL)
                      cmodels[r->cmodel_ip]->
                        wrapper(jp,norm,r->cmodel_ip_flags,r->cmodel_ip_coeffs);
                  }

                } else {
                    double x[3],v[3];
                    memcpy(x,ip->x,3*sizeof(double));
                    memcpy(v,ip->v,3*sizeof(double));

                    int id = MAXSMALLINT*random->uniform();
                    Particle::OnePart *particles = particle->particles;

                    int reallocflag =
                      particle->add_particle(id,r->products[j],ip->icell,
                                             x,v,0.0,0.0);
                    if (reallocflag) ip = particle->particles + (ip - particles);
                    jp = &particle->particles[particle->nlocal-1];

                    if (r->cmodel_jp != NOMODEL)
                      cmodels[r->cmodel_jp]->
                        wrapper(jp,norm,r->cmodel_jp_flags,r->cmodel_jp_coeffs);
                }
              }
            }
          }

          if (r->cmodel_ip != NOMODEL) velreset = 1;
          return (list[i] + 1);
          break;
        }

      case LH1:
        {
          ip->ispecies = r->products[0];
          if (r->cmodel_ip != NOMODEL)
            cmodels[r->cmodel_ip]->
              wrapper(ip,norm,r->cmodel_ip_flags,r->cmodel_ip_coeffs);

          if (r->cmodel_ip != NOMODEL) velreset = 1;
          return (list[i] + 1);
          break;
        }

      case LH3:
        {
          ip = NULL;
          return (list[i] + 1);
          break;
        }

      case CD:
        {
          ip = NULL;
          return (list[i] + 1);
          break;
        }

      case ER:
        {
          ip->ispecies = r->products[0];
          if (r->cmodel_ip != NOMODEL)
            cmodels[r->cmodel_ip]->
              wrapper(ip,norm,r->cmodel_ip_flags,r->cmodel_ip_coeffs);

          if (r->cmodel_ip != NOMODEL) velreset = 1;
          return (list[i] + 1);
          break;
        }

      case CI:
        {
          ip->ispecies = r->products[0];

          if (r->cmodel_ip != NOMODEL)
            cmodels[r->cmodel_ip]->
              wrapper(ip,norm,r->cmodel_ip_flags,r->cmodel_ip_coeffs);

          if (r->nprod_g_tot == 2) {
            double x[3],v[3];
            memcpy(x,ip->x,3*sizeof(double));
            memcpy(v,ip->v,3*sizeof(double));

            int id = MAXSMALLINT*random->uniform();
            Particle::OnePart *particles = particle->particles;

            if (r->stoich_products[0] == 2) {
              int reallocflag =
                particle->add_particle(id,r->products[0],ip->icell,x,v,0.0,0.0);
              if (reallocflag) ip = particle->particles + (ip - particles);
              jp = &particle->particles[particle->nlocal-1];

              if (r->cmodel_ip != NOMODEL)
                cmodels[r->cmodel_ip]->wrapper(jp,norm,r->cmodel_ip_flags,
                                               r->cmodel_ip_coeffs);
            } else {
              int reallocflag =
                particle->add_particle(id,r->products[1],ip->icell,x,v,0.0,0.0);
              if (reallocflag) ip = particle->particles + (ip - particles);
              jp = &particle->particles[particle->nlocal-1];

              if (r->cmodel_jp != NOMODEL)
                cmodels[r->cmodel_jp]->wrapper(jp,norm,r->cmodel_jp_flags,
                                               r->cmodel_jp_coeffs);
            }
          }

          if (r->cmodel_ip != NOMODEL) velreset = 1;
          return (list[i] + 1);
          break;
        }
      }
    }
  }

  // no reaction

  return 0;
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorb::tally_update()
{
  // tally only the gas phase reactions

  int nsingle_gs = nsingle;
  ntotal += nsingle;
  for (int i = 0; i < nlist_gs; i++) tally_total[i] += tally_single[i];

  // sync surface state across all procs
  // only done once every Nsync steps

  if (update->ntimestep % nsync) return;

  // perform on-surface chemistry for PS
  // will insert new particles desorbing from faces/surfs as needed
  // first sync gas/surf chem changes to surf states since last sync

  if (psflag) {
    if (mode == FACE) update_state_face();
    else if (mode == SURF) update_state_surf();
    PS_chemistry();
  }

  // update the state of all faces or surf elements
  // if no PS chemistry, syncs gas/surf chem changes to surf states
  // if yes PS chemistry, syncs PS chem changes to surf states

  if (mode == FACE) update_state_face();
  else if (mode == SURF) update_state_surf();

  // warn once if any face/surf now holds more adsorbate than it has sites for

  check_capacity();

  // tally only the surf phase reactions

  ntotal += nsingle - nsingle_gs;
  for (int i = nlist_gs; i < nlist; i++) tally_total[i] += tally_single[i];
}

/* ----------------------------------------------------------------------
   called when LB or adaptation changes grid, via grid->notify_changed()
   only relevant for mode = SURF and distributed surfs
   issue is the owned grid cells and their local+ghost surfs have changed
   need to realloc surf data structs for local+ghost data
---------------------------------------------------------------------- */

void SurfReactAdsorb::grid_changed()
{
  if (mode == FACE || !distributed) return;

  if (update->ntimestep % nsync)
    error->all(FLERR,"Grid changed on timestep when "
               "surf_react adsorb sync did not occur");

  // particles desorbed by PS_chemistry() on this step carry the local
  //   index of their surf in flag = PSURF + 1 + index for the next move,
  //   but the local surf lists have changed and particles may have
  //   migrated, so the index can name another surf
  // reset them to PSURF: still move by dtremain, without excluding a surf

  if (psflag) {
    Particle::OnePart *particles = particle->particles;
    int nlocal = particle->nlocal;
    for (int i = 0; i < nlocal; i++)
      if (particles[i].flag > PSURF) particles[i].flag = PSURF;
  }

  // realloc species_delta and mark, init to zeroes

  memory->destroy(surf_species_delta);
  int nall = surf->nlocal + surf->nghost;
  memory->create(surf_species_delta,nall,nspecies_surf,
                 "react/adsorb:surf_species_delta");
  if (nall) memset(&surf_species_delta[0][0],0,
                   (bigint) nall*nspecies_surf*sizeof(int));
  species_delta = surf_species_delta;

  memory->destroy(mark);
  memory->create(mark,nall,"react/adsorb:mark");
  if (nall) memset(mark,0,nall*sizeof(int));

  // inverse spread of tau from local to owned custom values
  // needed because local unique surfs have been performing PS chem
  //   and updating tau in local custom data struct
  // OK to invoke now after new grid and new surfs,
  //   b/c surf->unique and uniqueID store info from old local surfs

  if (psflag) surf->spread_inverse_custom(tau_index);

  // spread custom vec/array values to nlocal+nghost lines/tris

  surf->spread_custom(total_state_index);
  surf->spread_custom(species_state_index);
  surf->spread_custom(area_index);
  surf->spread_custom(weight_index);
  if (psflag) surf->spread_custom(tau_index);

  total_state = surf->eivec_local[surf->ewhich[total_state_index]];
  species_state = surf->eiarray_local[surf->ewhich[species_state_index]];
  area = surf->edvec_local[surf->ewhich[area_index]];
  weight = surf->edvec_local[surf->ewhich[weight_index]];
  if (psflag) tau = surf->edarray_local[surf->ewhich[tau_index]];

  // reset surf->unique and uniqueID vectors

  surf->assign_unique();
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorb::PS_chemistry()
{
  // zero the mypart vector of particles this proc is adding

  npart = 0;

  // extract list of Computes which tally reactions from Update
  // used by PS_react() to tally on-surface reactions

  if (mode == FACE) {
    ncompute_tally = update->nboundary_tally;
    clist_active = update->blist_active;
  } else if (mode == SURF) {
    ncompute_tally = update->nsurf_tally;
    clist_active = update->slist_active;
  }

  // for box faces: a single proc updates all faces
  // for surf elements: each proc updates Nsurf/P fraction of surfs
  //   for all: every Pth surf in nlocal
  //   for distributed: subset of nlocal surfs in surf->unique
  // only call PS_react() if this instance of surf react/adsorb matches
  //   the reaction model assigned to surf or face

  Surf::Line *lines = surf->lines;
  Surf::Tri *tris = surf->tris;
  int isc;

  if (mode == FACE) {
    if (me == 0) {
      for (int iface = 0; iface < nface; iface++) {
        if (domain->surf_react[iface] != this_index) continue;
        isc = domain->surf_collide[iface];
        PS_react(iface,isc,face_norm[iface]);
      }
    }

  } else if (mode == SURF) {
    if (!distributed) {
      int nslocal = surf->nlocal;
      if (domain->dimension == 2) {
        for (int isurf = me; isurf < nslocal; isurf += nprocs) {
          if (lines[isurf].isr != this_index) continue;
          isc = lines[isurf].isc;
          PS_react(isurf,isc,lines[isurf].norm);
          mark[isurf] = 1;
        }
      } else {
        for (int isurf = me; isurf < nslocal; isurf += nprocs) {
          if (tris[isurf].isr != this_index) continue;
          isc = tris[isurf].isc;
          PS_react(isurf,isc,tris[isurf].norm);
          mark[isurf] = 1;
        }
      }

    } else {
      int *unique = surf->unique;
      int nunique = surf->nunique;
      int isurf;

      if (domain->dimension == 2) {
        for (int m = 0; m < nunique; m++) {
          isurf = unique[m];
          if (lines[isurf].isr != this_index) continue;
          isc = lines[isurf].isc;
          PS_react(isurf,isc,lines[isurf].norm);
          mark[isurf] = 1;
        }
      } else {
        for (int m = 0; m < nunique; m++) {
          isurf = unique[m];
          if (tris[isurf].isr != this_index) continue;
          isc = tris[isurf].isc;
          PS_react(isurf,isc,tris[isurf].norm);
          mark[isurf] = 1;
        }
      }
    }
  }

  // allpart = nall-length vector of particles all procs are adding
  //   due to desorption reactions from faces or surfs
  // accumulate via Allgatherv

  // sum in bigint, then check the Allgatherv of all added particles
  //   to every proc stays under 2 GB, since its counts/displs are int

  bigint npart_big = npart;
  bigint nall_big;
  MPI_Allreduce(&npart_big,&nall_big,1,MPI_SPARTA_BIGINT,MPI_SUM,world);
  if (nall_big > (bigint) (MAXSMALLINT/sizeof(AddParticle)))
    error->one(FLERR,"Too many particles added by surf reactions, "
               "allgathered byte count exceeds 2 GB");
  int nall = nall_big;

  if (nall > maxallpart) {
    while (maxallpart < nall) maxallpart += DELTA_PART;
    memory->sfree(allpart);
    allpart = (AddParticle *)
      memory->smalloc(maxallpart*sizeof(AddParticle),"sr_adsorb:allpart");
  }

  int nsend = npart*sizeof(AddParticle);
  MPI_Allgather(&nsend,1,MPI_INT,recvcounts,1,MPI_INT,world);
  displs[0] = 0;
  for (int i = 1; i < nprocs; i++) displs[i] = displs[i-1] + recvcounts[i-1];

  MPI_Allgatherv(mypart,nsend,MPI_CHAR,allpart,recvcounts,displs,MPI_CHAR,world);

  // loop over all particles
  // check if inside a child cell I own via id_find_child()
  //   if child cells is a split cell, find subcell via update->split()
  // if not, skip the particle, another proc will add it
  // if yes, add it to particle list using values in allpart
  // dtremain and flag must be set separately
  // flag lets the next move() advance the particle by dtremain,
  //   set in PS_react(), instead of a full timestep, as for particles
  //   inserted by fix emit/face (PINSERT) or fix emit/surf
  //   (PSURF + 1 + surf index)
  // PSURF also excludes the surf element the particle desorbs from in
  //   its first move, the local index of that surf is found by its ID
  //   among the surfs of the grid cell, if not found use PINSERT
  // grid_changed() drops the exclusion if load balancing or adaptation
  //   changes the local surf lists before that move
  // grid->hash must be filled to use grid->id_find_child()
  // NOTE: does this need logic for handling split cells ?

  Grid::ChildCell *cells = grid->cells;
  double *boxlo = domain->boxlo;
  double *boxhi = domain->boxhi;
  int dimension = domain->dimension;

  int icell;
  double *x;
  AddParticle *p;

  for (int i = 0; i < nall; i++) {
    p = &allpart[i];
    x = p->x;

    icell = grid->id_find_child(0,0,boxlo,boxhi,x);
    if (icell < 0) continue;
    if (icell >= grid->nlocal) continue;
    if (cells[icell].nsplit > 1) {
      if (dimension == 3) icell = update->split3d(icell,x);
      else icell = update->split2d(icell,x);
    }

    particle->add_particle(p->id,p->ispecies,icell,p->x,p->v,p->erot,p->evib);
    Particle::OnePart *ip = &particle->particles[particle->nlocal-1];
    ip->dtremain = p->dtremain;
    ip->flag = PINSERT;

    // set custom particle attributes, e.g. vib mode levels or
    //   ambipolar ion flag, at the wall temperature of the desorption,
    //   as SurfCollideDiffuse::collide() does for surface reaction products

    // levels its collision model set are kept: temp_vib < 0

    if (modify->n_update_custom) {
      double vstream[3] = {0.0,0.0,0.0};
      double tvib = p->temp;
      if (p->nlevel) {
        int index_vibmode = particle->find_custom((char *) "vibmode");
        int *levels = particle->eiarray[particle->ewhich[index_vibmode]]
          [particle->nlocal-1];
        for (int imode = 0; imode < p->nlevel; imode++)
          levels[imode] = p->level[imode];
        tvib = -1.0;
      }
      modify->update_custom(particle->nlocal-1,p->temp,p->temp,tvib,vstream);
    }

    if (p->surfid) {
      int nsurf = cells[icell].nsurf;
      surfint *csurfs = cells[icell].csurfs;
      for (int m = 0; m < nsurf; m++) {
        int jsurf = csurfs[m];
        surfint id = (dimension == 3) ? surf->tris[jsurf].id :
          surf->lines[jsurf].id;
        if (id == p->surfid) {
          ip->flag = PSURF + 1 + jsurf;
          break;
        }
      }
    }
  }
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorb::update_state_face()
{
  int i,j;

  // sum perspecies deltas across all procs
  // sum in bigint: an MPI_INT sum overflows at large proc counts

  int n = nface*nspecies_surf;
  bigint *delta_big,*sum_big;
  memory->create(delta_big,n,"sr_adsorb:delta_big");
  memory->create(sum_big,n,"sr_adsorb:sum_big");
  for (i = 0; i < n; i++) delta_big[i] = (&species_delta[0][0])[i];
  MPI_Allreduce(delta_big,sum_big,n,MPI_SPARTA_BIGINT,MPI_SUM,world);
  for (i = 0; i < n; i++) (&face_sum_delta[0][0])[i] = sum_big[i];
  memory->destroy(delta_big);
  memory->destroy(sum_big);

  // new perspecies state = old perspecies state + summed delta
  // insure no counts < 0
  // new total state = sum of new perspecies state over species
  // re-initialize species_delta, i.e. face_species_delta

  for (i = 0; i < nface; i++) {
    bigint tot = 0;
    for (j = 0; j < nspecies_surf; j++) {
      bigint newval = (bigint) species_state[i][j] + face_sum_delta[i][j];
      species_state[i][j] = MAX((bigint) 0,newval);
      tot += species_state[i][j];
      species_delta[i][j] = 0;
    }
    total_state[i] = tot;
  }
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorb::update_state_surf()
{
  int i,j,isr;

  // use species_delta for my nlocal+nghost surfs to create:
  //   ntally = # of surfs I marked
  //   idsurf = surf ID for each marked surf
  //   incollate = species deltas for each marked surf
  // re-zero species_delta values for each marked surf
  // also clear mark

  Surf::Line *lines = surf->lines;
  Surf::Tri *tris = surf->tris;
  int nall = surf->nlocal + surf->nghost;

  int ntally = 0;

  if (domain->dimension == 2) {
    for (int i = 0; i < nall; i++) {
      if (!mark[i]) continue;

      mark[i] = 0;
      isr = lines[i].isr;
      if (surf->sr[isr] != this) continue;

      if (ntally == maxtally) {
        maxtally += DELTA_TALLY;
        memory->grow(tally2surf,maxtally,"react/adsorb:tally2surf");
        memory->grow(incollate,maxtally,nspecies_surf,
                     "react/adsorb:incollate");
      }

      tally2surf[ntally] = lines[i].id;
      for (j = 0; j < nspecies_surf; j++) {
        incollate[ntally][j] = species_delta[i][j];
        species_delta[i][j] = 0;
      }
      ntally++;
    }

  } else {
    for (int i = 0; i < nall; i++) {
      if (!mark[i]) continue;
      mark[i] = 0;
      isr = tris[i].isr;
      if (surf->sr[isr] != this) continue;

      if (ntally == maxtally) {
        maxtally += DELTA_TALLY;
        memory->grow(tally2surf,maxtally,"react/adsorb:tally2surf");
        memory->grow(incollate,maxtally,nspecies_surf,
                     "react/adsorb:incollate");
      }

      tally2surf[ntally] = tris[i].id;
      for (j = 0; j < nspecies_surf; j++) {
        incollate[ntally][j] = species_delta[i][j];
        species_delta[i][j] = 0;
      }
      ntally++;
    }
  }

  // collate the tallies
  // input: ntally, tally2surf, incollate
  // output: outcollate = summed values for surfs I own

  surf->collate_array(ntally,nspecies_surf,tally2surf,incollate,outcollate);

  // update custom species_state array with outcollate values
  //   outcollate = summed deltas to species_state from all contributing procs
  // insure no species counts < 0
  // set total_state = sum of species_state over species
  // total_state and species_state must be for owned, not local values

  total_state = surf->eivec[surf->ewhich[total_state_index]];
  species_state = surf->eiarray[surf->ewhich[species_state_index]];

  int nsown = surf->nown;

  for (i = 0; i < nsown; i++) {
    bigint tot = 0;
    for (j = 0; j < nspecies_surf; j++) {
      // clamp at zero before the cast: net desorption can drive the sum
      //   negative, and the state is stored in an int custom vector
      double newval = species_state[i][j] + outcollate[i][j];
      newval = MAX(0.0,newval);
      species_state[i][j] = static_cast<int> (newval);
      tot += species_state[i][j];
    }
    total_state[i] = tot;
  }

  // spread new total and species state to all nlocal+nghost surfs
  // reset total_state and species_state to local values

  surf->spread_custom(total_state_index);
  surf->spread_custom(species_state_index);

  total_state = surf->eivec_local[surf->ewhich[total_state_index]];
  species_state = surf->eiarray_local[surf->ewhich[species_state_index]];
}

/* ----------------------------------------------------------------------
   warn once if any face/surf holds more adsorbate than it has sites for
   adsorption events of an entire Nsync window are folded into the state
     against the coverage stored at the previous sync, so a window whose
     influx exceeds the capacity of a face/surf overshoots it, leaving a
     state whose coverage exceeds one
   react() clamps the coverage so the reaction probabilities stay physical,
     but the stored state itself is not, so tell the user rather than
     letting a saturated surface look like a healthy one
------------------------------------------------------------------------- */

void SurfReactAdsorb::check_capacity()
{
  if (!firstwarn_capacity) return;

  double fnum_inv = 1.0/update->fnum;
  int flag = 0;

  // stop at the first over-capacity element: this runs every Nsync step until
  //   the warning fires, and one is enough to fire it

  if (mode == FACE) {
    for (int i = 0; i < nface; i++)
      if (total_state[i] > ceil(max_cover*area[i]*fnum_inv/weight[i])) {
        flag = 1;
        break;
      }

  } else {
    Surf::Line *lines = surf->lines;
    Surf::Tri *tris = surf->tris;
    int dimension = domain->dimension;
    int isr;

    for (int i = 0; i < surf->nlocal; i++) {
      if (dimension == 2) isr = lines[i].isr;
      else isr = tris[i].isr;
      if (isr < 0 || surf->sr[isr] != this) continue;
      if (total_state[i] > ceil(max_cover*area[i]*fnum_inv/weight[i])) {
        flag = 1;
        break;
      }
    }
  }

  // firstwarn_capacity is identical on all procs, so this is collective

  int flagall;
  MPI_Allreduce(&flag,&flagall,1,MPI_INT,MPI_MAX,world);
  if (!flagall) return;

  firstwarn_capacity = 0;
  if (comm->me == 0)
    error->warning(FLERR,"Surf_react adsorb adsorbate count exceeds surface "
                   "site capacity, coverage clamped at one: reduce nsync or "
                   "fnum, or increase max_cover");
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorb::init_reactions_gs()
{
  // convert species IDs to species indices
  // flag reactions as active/inactive depending on whether all species exist

  for (int m = 0; m < nlist_gs; m++) {
    OneReaction_GS *r = &rlist_gs[m];
    r->active = 1;
    for (int i = 0; i < r->nreactant; i++) {
      r->reactants[i] = particle->find_species(r->id_reactants[i]);
      if (r->reactants[i] < 0) {
        r->active = 0;
        break;
      }
      if (r->state_reactants[i][0] == 's') {
        r->reactants_ad_index[i] = find_surf_species(r->id_reactants[i]);
        if (r->reactants_ad_index[i] < 0) {
          r->active = 0;
          break;
        }
      }
      else r->reactants_ad_index[i] = -1;
    }

    for (int i = 0; i < r->nproduct; i++) {
      r->products[i] = particle->find_species(r->id_products[i]);
      if (r->products[i] < 0) {
        r->active = 0;
        break;
      }
      if (r->state_products[i][0] == 's') {
        r->products_ad_index[i] = find_surf_species(r->id_products[i]);
        if (r->products_ad_index[i] < 0) {
          r->active = 0;
          break;}
      }
      else r->products_ad_index[i] = -1;
    }
  }

  // count possible reactions for each species

  memory->destroy(reactions_gs);
  int nspecies = particle->nspecies;
  reactions_gs = memory->create(reactions_gs,nspecies,
                             "surf_adsorb:reactions");

  for (int i = 0; i < nspecies; i++) reactions_gs[i].n = 0;

  int n = 0;
  for (int m = 0; m < nlist_gs; m++) {
    OneReaction_GS *r = &rlist_gs[m];
    if (!r->active) continue;
    int i = r->reactants[0];
    reactions_gs[i].n++;
    n++;
  }

  // allocate indices_gs = entire list of reactions for all I species

  memory->destroy(indices_gs);
  memory->create(indices_gs,n,"surf_adsorb:indices_gs");

  // reactions_gs[i].list = offset into full indices_gs vector

  int offset = 0;
  for (int i = 0; i < nspecies; i++) {
    reactions_gs[i].list = &indices_gs[offset];
    offset += reactions_gs[i].n;
  }

  // reactions_gs[i].list = indices_gs of possible reactions for each species

  for (int i = 0; i < nspecies; i++) reactions_gs[i].n = 0;

  for (int m = 0; m < nlist_gs; m++) {
    OneReaction_GS *r = &rlist_gs[m];
    if (!r->active) continue;
    int i = r->reactants[0];
    reactions_gs[i].list[reactions_gs[i].n++] = m;
  }

  // allocate reusable scratch buffer for per-reaction probabilities in react()
  // size = max # of possible reactions for any single species

  int maxn = 0;
  for (int i = 0; i < nspecies; i++) maxn = MAX(maxn,reactions_gs[i].n);
  memory->destroy(prob_value);
  prob_value = NULL;
  if (maxn) memory->create(prob_value,maxn,"surf_adsorb:prob_value");

  // check that summed reaction probabilities for each species <= 1.0

//  double sum;
//  for (int i = 0; i < nspecies; i++) {
//    sum = 0.0;
//    for (int j = 0; j < reactions_gs[i].n; j++)
//      sum += rlist_gs[reactions_gs[i].list[j]].coeff[0];
//    if (sum > 1.0)
//      error->all(FLERR,"Surface reaction probability for a species > 1.0");
//  }
}

/* ---------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   check that reaction-file species token has format [N]ID(S) or [N]ID(Sc)
   N = optional single-digit stoichiometry, ID = 1 or more chars,
   S = single state char, c = optional catalytic flag
   guards the fixed-offset parsing in readfile_gs() and readfile_ps()
------------------------------------------------------------------------- */

static int valid_species_token(const char *word)
{
  int len = strlen(word);
  int start = isdigit(word[0]) ? 1 : 0;
  if (len - start < 4) return 0;
  if (word[len-1] != ')') return 0;
  int nstate = (word[len-2] == 'c' && len - start >= 5) ? 3 : 2;
  const char *paren = strchr(word+start,'(');
  if (!paren) return 0;
  if (paren == word+start) return 0;
  if (word+len-1 - paren != nstate) return 0;
  if (nstate == 2 && word[len-2] == 'c') return 0;
  return 1;
}

void SurfReactAdsorb::readfile_gs(char *fname)
{
  int n,n1,n2,eof;
  char line1[MAXLINE],line2[MAXLINE];
  char copy1[MAXLINE],copy2[MAXLINE];
  char *word;
  OneReaction_GS *r;

  // proc 0 opens file

  if (me == 0) {
    fp = fopen(fname,"r");
    if (fp == NULL) {
      char str[128];
      snprintf(str,sizeof(str),"Cannot open reaction file %s",fname);
      error->one(FLERR,str);
    }
  }

  // read reactions one at a time and store their info in rlist_gs

  while (1) {
    if (me == 0) eof = readone(line1,line2,n1,n2);
    MPI_Bcast(&eof,1,MPI_INT,0,world);
    if (eof) break;

    MPI_Bcast(&n1,1,MPI_INT,0,world);
    MPI_Bcast(&n2,1,MPI_INT,0,world);
    MPI_Bcast(line1,n1,MPI_CHAR,0,world);
    MPI_Bcast(line2,n2,MPI_CHAR,0,world);

    if (nlist_gs == maxlist_gs) {
      maxlist_gs += DELTALIST;
      rlist_gs = (OneReaction_GS *)
        memory->srealloc(rlist_gs,maxlist_gs*sizeof(OneReaction_GS),
                         "surf_react/GS:rlist_gs");

      for (int i = nlist_gs; i < maxlist_gs; i++) {
        r = &rlist_gs[i];
        r->nreactant = r->nproduct = 0;
        r->nprod_g = r->nprod_g_tot = 0;
        r->id = NULL;
        r->id_reactants = new char*[MAXREACTANT_GS];
        r->id_products = new char*[MAXPRODUCT_GS];
        r->state_reactants = new char*[MAXREACTANT_GS];
        r->state_products = new char*[MAXPRODUCT_GS];
        r->part_reactants = new int[MAXREACTANT_GS];
        r->part_products = new int[MAXPRODUCT_GS];
        r->stoich_reactants = new int[MAXREACTANT_GS];
        r->stoich_products = new int[MAXPRODUCT_GS];
        r->reactants = new int[MAXREACTANT_GS];
        r->products = new int[MAXPRODUCT_GS];
        r->reactants_ad_index = new int[MAXREACTANT_GS];
        r->products_ad_index = new int[MAXPRODUCT_GS];
        r->coeff = new double[MAXCOEFF_GS];
        r->cmodel_ip = NOMODEL;
        r->cmodel_ip_flags = NULL;
        r->cmodel_ip_coeffs = NULL;
        r->cmodel_jp = NOMODEL;
        r->cmodel_jp_flags = NULL;
        r->cmodel_jp_coeffs = NULL;
      }
    }

    strcpy(copy1,line1);
    strcpy(copy2,line2);

    r = &rlist_gs[nlist_gs];

    int side = 0;
    int species = 1;
    int start = 0;

    // process 1st line of reaction

    n = strlen(line1) - 1;
    r->id = new char[n+1];
    strncpy(r->id,line1,n);
    r->id[n] = '\0';

    word = strtok(line1," \t\n");

    while (1) {
      if (!word) {
        if (side == 0) {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Invalid reaction formula in file");
        }
        if (species) {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Invalid reaction formula in file");
        }
        break;
      }

      if (species) {
        species = 0;
        if (side == 0) {
          if (r->nreactant == MAXREACTANT_GS) {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Too many reactants in a reaction formula");
            }
          if (!valid_species_token(word)) {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Invalid species format in reaction file");
          }
          n = strlen(word) + 1;
          start = 0;
          r->part_reactants[r->nreactant] = 1;
          r->stoich_reactants[r->nreactant] = 1;
          if (word[n-2] != ')') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Specify the state of the reactants");
          }
          if (word[n-3] == 'c') {
            r->part_reactants[r->nreactant] = 0;
            n--;
          }
          /*
          if (r->nreactant == 0 && word[n-3] != 'g') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"The first reactant must be gas phase");
          }
          */
          if (r->nreactant != 0 && word[n-3] == 'g') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Only one gas phase reactant can be present");
          }
          if (r->part_reactants[r->nreactant] == 0 && word[n-3] == 'g') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Gas phase reactants cannot be catalytic");
          }
          if (r->part_reactants[r->nreactant] == 0 && word[n-3] == 'b') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Bulk phase reactants cannot be catalytic");
          }
          if (isdigit(word[0])) {
            r->stoich_reactants[r->nreactant] = atoi(word);
            start=1;
          }
          r->id_reactants[r->nreactant] = new char[n-start-3];
          strncpy(r->id_reactants[r->nreactant],&(word[start]),n-start-4);
          r->id_reactants[r->nreactant][n-start-4] = '\0';
          r->state_reactants[r->nreactant] = new char[1]();
          strncpy(r->state_reactants[r->nreactant],1+strstr(word,"("),1);
          r->nreactant++;

        } else {
          if (r->nproduct == MAXPRODUCT_GS) {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Too many products in a reaction formula");
          }

          if (!valid_species_token(word)) {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Invalid species format in reaction file");
          }
          n = strlen(word) + 1;
          start = 0;
          r->part_products[r->nproduct] = 1;
          r->stoich_products[r->nproduct] = 1;
          if (word[n-2] != ')') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Specify the state of the products");
          }
          if (word[n-3] == 'c') {
            r->part_products[r->nproduct] = 0;
            n--;
          }
          if (r->part_products[r->nproduct] == 0 && word[n-3] == 'g') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Gas phase products cannot be catalytic");
          }
          if (r->part_products[r->nproduct] == 0 && word[n-3] == 'b') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Bulk phase products cannot be catalytic");
          }
          if (isdigit(word[0])) {
            r->stoich_products[r->nproduct] = atoi(word);
            start=1;
          }
          r->id_products[r->nproduct] = new char[n-start-3]();
          strncpy(r->id_products[r->nproduct],&(word[start]),n-start-4);
          r->id_products[r->nproduct][n-start-4] = '\0';
          r->state_products[r->nproduct] = new char[1]();
          strncpy(r->state_products[r->nproduct],1+strstr(word,"("),1);

          if(r->state_products[r->nproduct][0] == 'g')
            {
              r->nprod_g++;
              r->nprod_g_tot += r->stoich_products[r->nproduct];
            }

          r->nproduct++;
        }

      } else {
        species = 1;
        if (strcmp(word,"+") == 0) {
          word = strtok(NULL," \t\n");
          continue;
        }
        if (strcmp(word,"-->") != 0) {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Invalid reaction formula in file");
        }
        side = 1;
      }

      word = strtok(NULL," \t\n");
    }

    // replace single NULL product with no products

    if (r->nproduct == 1 && strcmp(r->id_products[0],"NULL") == 0) {
      delete [] r->id_products[0];
      r->id_products[0] = NULL;
      r->nproduct = 0;
    }

    // process 2nd line of reaction

    word = strtok(line2," \t\n");
    if (!word) {
      print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction type in file");
    }

    r->ncoeff = 0;
    if (strcmp(word,"D") == 0 || strcmp(word,"d") == 0) {
      r->type = DISSOCIATION;
    } else if (strcmp(word,"E") == 0 || strcmp(word,"e") == 0) {
      r->type = EXCHANGE;
    } else if (strcmp(word,"R") == 0 || strcmp(word,"r") == 0) {
      r->type = RECOMBINATION;
    } else if (strcmp(word,"AA") == 0 || strcmp(word,"aa") == 0) {
      r->type = AA;
      r->ncoeff = 1;
    } else if (strcmp(word,"DA")==0 || strcmp(word,"da")==0) {
      r->type = DA;
      r->ncoeff = 1;
    } else if (strcmp(word,"LH1") == 0 || strcmp(word,"lh1") == 0) {
      r->type = LH1;
      r->ncoeff = 1;
    } else if (strcmp(word,"LH3") == 0 || strcmp(word,"lh3") == 0) {
      r->type = LH3;
      r->ncoeff = 1;
    } else if (strcmp(word,"CD") == 0 || strcmp(word,"cd") == 0) {
      r->type = CD;
      r->ncoeff = 1;
    } else if (strcmp(word,"ER") == 0 || strcmp(word,"er") == 0) {
      r->type = ER;
    } else if (strcmp(word,"CI") == 0 || strcmp(word,"ci") == 0) {
      r->type = CI;
    } else {
      print_reaction(copy1,copy2);
      error->all(FLERR,"Invalid reaction type in file");
    }

    word = strtok(NULL," \t\n");
    if (!word) {
      print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction type in file");
    }

    if (word[0] == 'S' || word[0] == 's') {
      r->style = SIMPLE; r->ncoeff += 1;
    } else if (word[0] == 'A' || word[0] == 'a') {
      r->style = ARRHENIUS; r->ncoeff += 3;
    } else {
      print_reaction(copy1,copy2);
      error->all(FLERR,"Invalid reaction type in file");
    }

    for (int i = 0; i < r->ncoeff; i++) {
      word = strtok(NULL," \t\n");
      if (!word) {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction coefficients in file");
      }
      r->coeff[i] = input->numeric(FLERR,word);
    }

    r->kisliuk_flag = 0;
    r->energy_flag = 0;

    word = strtok(NULL," \t\n");
    while (word != NULL) {
      if (strcmp(word,"kisliuk") == 0) {
        r->kisliuk_flag = 1;
        for (int i = 0; i < 3; i++) {
          word = strtok(NULL," \t\n");
          if (!word) {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Invalid reaction coefficients in file");
          }
          r->kisliuk_coeff[i] = input->numeric(FLERR,word);
        }
      } else if (strcmp(word,"energy") == 0)
      {
        if (r->type != CI)
        {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Energy option can only be used to define "
                     "the reaction rate constant in CI reaction");
        }

        r->energy_flag = 1;
        for (int i = 0; i < 2; i++) {
          word = strtok(NULL," \t\n");
          if (!word) {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Invalid reaction coefficients in file");
          }
          r->energy_coeff[i] = input->numeric(FLERR,word);
        }
      } else {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction type in file");
      }
      word = strtok(NULL," \t\n");
    }

    /*
    word = strtok(NULL," \t\n");
    if (word) {
      print_reaction(copy1,copy2);
      error->all(FLERR,"Too many coefficients in a reaction formula");
    }
    */

    // ERROR CHECKS
    // check that reactant/product counts are consistent with type
    /*
    int n_reactant_exp, n_product_exp;

    if (r->type == DISSOCIATION) {
      n_reactant_exp = 1;
      n_product_exp = 2;
    }
    */

    if (r->state_reactants[0][0] != 'g') {
      print_reaction(copy1,copy2);
      error->all(FLERR,"The first reactant must be gas phase");
    }

    if (r->nprod_g_tot > 2) {
      print_reaction(copy1,copy2);
      error->all(FLERR,"Number of gas phase products cannot be greater than 2");
    }

    /*
    if (r->type == DISSOCIATION) {
      if (r->nreactant != 1 || r->nproduct != 2) {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction type in file");
      }
    } else if (r->type == EXCHANGE) {
      if (r->nreactant != 1 || r->nproduct != 1) {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction type in file");
      }
    } else if (r->type == RECOMBINATION) {
      if (r->nreactant != 1 || r->nproduct != 0) {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction type in file");
      }
      */
    //} else

    switch (r->type) {

    case DISSOCIATION:
      {
        /*
          if (r->nreactant != 1 || r->nproduct != 2)
          {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Invalid reaction type in file");
          }
        */
        if (r->kisliuk_flag)
        {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Kisliuk option can only be used to define the reaction rate constant in adsorption mediated reaction such as AA, DA, LH1, LH3, and CD");
        }
        break;
      }

    case EXCHANGE:
      {
        /*
          if (r->nreactant != 1 || r->nproduct != 1)
          {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Invalid reaction type in file");
          }
        */
        if (r->kisliuk_flag)
        {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Kisliuk option can only be used to define the reaction rate constant in adsorption mediated reaction such as AA, DA, LH1, LH3, and CD");
        }
        break;
      }

    case RECOMBINATION:
      {
        /*
          if (r->nreactant != 1 || r->nproduct != 0)
          {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Invalid reaction type in file");
          }
        */
        if (r->kisliuk_flag)
        {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Kisliuk option can only be used to define the reaction rate constant in adsorption mediated reaction such as AA, DA, LH1, LH3, and CD");
        }
        break;
      }

    case AA:
      {
        if (r->state_products[0][0] != 's') {
          print_reaction(copy1,copy2);
          error->all(FLERR,
                     "First product must be surface phase in AA reaction");
        }
        break;
      }

    case DA:
      {
        if (r->state_products[0][0] == 'g') {
          print_reaction(copy1,copy2);
          error->all(FLERR,
                     "First product must be surface or bulk phase in DA reaction");
        }
        /*
        for (int i=2; i < r->nproduct; i++) {
          if (r->state_products[i][0] == 'g') {
            print_reaction(copy1,copy2);
            error->all(FLERR,
                       "Gas phase species must be second product "
                       "in DA reaction");
          }
        }
        */
        break;
      }

    case LH1:
      {
        if (r->state_products[0][0] != 'g') {
          print_reaction(copy1,copy2);
          error->all(FLERR,
                     "First product must be gas phase in LH1 reaction");
        }
        break;
      }

    case LH3:
      {
        if (r->state_products[0][0] != 's') {
          print_reaction(copy1,copy2);
          error->all(FLERR,
                     "First product must be surface phase in LH3 reaction");
        }
        break;
      }

    case CD:
      {
        if (r->state_products[0][0] != 'b') {
          print_reaction(copy1,copy2);
          error->all(FLERR,"First product must be bulk phase in CD reaction");
        }
        break;
      }

    case ER:
      {
        if (r->state_products[0][0] != 'g') {
          print_reaction(copy1,copy2);
          error->all(FLERR,"First product must be gas phase in ER reaction");
        }
        if (r->kisliuk_flag)
        {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Kisliuk option can only be used to define the reaction rate constant in adsorption mediated reaction such as AA, DA, LH1, LH3, and CD");
        }
        break;
      }

    case CI:
      {
        if (r->state_products[0][0] != 'g') {
          print_reaction(copy1,copy2);
          error->all(FLERR,"First product must be gas phase in CI reaction");
        }

        for (int i=2; i < r->nproduct; i++) {
          if (r->state_products[i][0] == 'g'){
            print_reaction(copy1,copy2);
            error->all(FLERR,"Gas phase species must be first or "
                       "second product in CI reaction");
          }
        }

        if (r->kisliuk_flag)
        {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Kisliuk option can only be used to define the reaction rate constant in adsorption mediated reaction such as AA, DA, LH1, LH3, and CD");
        }
        break;
      }
    }

    r->k_react = r->coeff[0];
    if (r->style == ARRHENIUS)
      r->k_react = r->k_react * pow(twall,r->coeff[1]) *
        exp(-r->coeff[2]/(twall));

    // process 3rd line of reaction
    // NOTE: RIGHT HERE

    // nextra = # of extra lines to read in this reaction: 0,1,2
    // please add some code that computes nextra based on gas species count

    int nextra = r->nprod_g;

    // NOTE: END of ADDED CODE

    if (nextra == 0) {
      nlist_gs++;
      continue;
    }

    if (me == 0) eof = readextra(nextra,line1,line2,n1,n2);
    MPI_Bcast(&eof,1,MPI_INT,0,world);
    if (eof) error->all(FLERR,"Missing line(s) for collision model to use");

    MPI_Bcast(&n1,1,MPI_INT,0,world);
    MPI_Bcast(line1,n1,MPI_CHAR,0,world);
    if (nextra == 2) {
      MPI_Bcast(&n2,1,MPI_INT,0,world);
      MPI_Bcast(line2,n2,MPI_CHAR,0,world);
    }

    // process reactions for particles IP and JP, if they exist

    for (int m = 1; m <= nextra; m++) {
      int nwords;
      if (m == 1) nwords = input->count_words(line1);
      if (m == 2) nwords = input->count_words(line2);

      if (nwords == 0) {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction collide style in file");
      }

      // convert line into char **words
      // leave space for leading ID arg = "react_adsorb"
      // doesn't matter that all saved models will have same ID

      nwords++;
      char **words = new char*[nwords];
      words[0] = (char *) "react_adsorb";

      int narg = 1;
      if (m == 1) words[narg] = strtok(line1," \t\n");
      if (m == 2) words[narg] = strtok(line2," \t\n");
      narg++;

      while (narg < nwords) {
        words[narg] = strtok(NULL," \t\n");
        narg++;
      }

      // create an instance of a SurfCollide model
      // supported models are in enum above and in this if/then/else block

      int model,nflags,ncoeffs;
      int *flags = NULL;
      double *coeffs = NULL;
      SurfCollide *sc;

      if (strcmp(words[1],"none") == 0) {
        model = NOMODEL;
        nflags = ncoeffs = 0;
        sc = NULL;
      } else if (strcmp(words[1],"specular") == 0) {
        model = SPECULAR;
        nflags = 1;
        ncoeffs = 0;
        sc = new SurfCollideSpecular(sparta,nwords,words);
      } else if (strcmp(words[1],"diffuse") == 0) {
        model = DIFFUSE;
        nflags = 0;
        ncoeffs = 2;
        sc = new SurfCollideDiffuse(sparta,nwords,words);
      } else if (strcmp(words[1],"adiabatic") == 0) {
        model = ADIABATIC;
        nflags = ncoeffs = 0;
        sc = new SurfCollideAdiabatic(sparta,nwords,words);
      } else if (strcmp(words[1],"cll") == 0) {
        model = CLL;
        nflags = 1;
        ncoeffs = 6;
        sc = new SurfCollideCLL(sparta,nwords,words);
      } else if (strcmp(words[1],"td") == 0) {
        model = TD;
        nflags = 3;
        ncoeffs = 8;
        sc = new SurfCollideTD(sparta,nwords,words);
      } else if (strcmp(words[1],"impulsive") == 0) {
        model = IMPULSIVE;
        nflags = 4;
        ncoeffs = 11;
        sc = new SurfCollideImpulsive(sparta,nwords,words);
      } else {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction collide style in file");
      }

      delete [] words;

      // use parsing from SurfCollide instance to fill flags, coeffs

      if (nflags) flags = new int[nflags];
      if (ncoeffs) coeffs = new double[ncoeffs];
      if (model != NOMODEL) sc->flags_and_coeffs(flags,coeffs);

      // if first SurfCollide instance of a particular style, save in cmodels
      // else delete it

      if (cmodels[model] == NULL) cmodels[model] = sc;
      else delete sc;

      // populate reaction-specific collision model settings

      if (m == 1) {
        r->cmodel_ip = model;
        r->cmodel_ip_flags = flags;
        r->cmodel_ip_coeffs = coeffs;
      } else if (m == 2) {
        r->cmodel_jp = model;
        r->cmodel_jp_flags = flags;
        r->cmodel_jp_coeffs = coeffs;
      }
    }

    // if nextra == 2, check that IP and JP models are both defined or neither

    if (nextra == 2)
      if ((r->cmodel_ip == NOMODEL && r->cmodel_jp != NOMODEL) ||
          (r->cmodel_ip != NOMODEL && r->cmodel_jp == NOMODEL)) {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Both or neither collide styles must be defined");
      }

    // increment reaction count

    nlist_gs++;
  }

  // close reaction file

  if (me == 0) fclose(fp);
}

/* ---------------------------------------------------------------------- */

char *SurfReactAdsorb::reactionID(int m)
{
  if (m < nlist_gs) return rlist_gs[m].id;
  return rlist_ps[m-nlist_gs].id;
}

/* ---------------------------------------------------------------------- */

int SurfReactAdsorb::match_reactant(char *species, int m)
{
  if (m < nlist_gs) {
    for (int i = 0; i < rlist_gs[m].nreactant; i++)
      if (strcmp(species,rlist_gs[m].id_reactants[i]) == 0) return 1;
  } else {
    OneReaction_PS *r = &rlist_ps[m-nlist_gs];
    for (int i = 0; i < r->nreactant; i++)
      if (strcmp(species,r->id_reactants[i]) == 0) return 1;
  }
  return 0;
}

/* ---------------------------------------------------------------------- */

int SurfReactAdsorb::match_product(char *species, int m)
{
  if (m < nlist_gs) {
    for (int i = 0; i < rlist_gs[m].nproduct; i++)
      if (strcmp(species,rlist_gs[m].id_products[i]) == 0) return 1;
  } else {
    OneReaction_PS *r = &rlist_ps[m-nlist_gs];
    for (int i = 0; i < r->nproduct; i++)
      if (strcmp(species,r->id_products[i]) == 0) return 1;
  }
  return 0;
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorb::init_reactions_ps()
{
  // convert species IDs to species indices_ps
  // flag reactions as active/inactive_ps depending on whether all species exist

  for (int m = 0; m < nlist_ps; m++) {
    OneReaction_PS *r = &rlist_ps[m];
    r->active = 1;
    for (int i = 0; i < r->nreactant; i++) {
      r->reactants[i] = particle->find_species(r->id_reactants[i]);
      if (r->reactants[i] < 0) {
        r->active = 0;
        break;
      }
      if (r->state_reactants[i][0] == 's') {
        r->reactants_ad_index[i] = find_surf_species(r->id_reactants[i]);
        if ( r->reactants_ad_index[i] < 0) {
        r->active = 0;
        break;
        }
    }
    else r->reactants_ad_index[i] = -1; // SGK_change
    }
    for (int i = 0; i < r->nproduct; i++) {
      r->products[i] = particle->find_species(r->id_products[i]);
      if (r->products[i] < 0) {
        r->active = 0;
        break;
      }
      if (r->state_products[i][0] == 's') {
        r->products_ad_index[i] = find_surf_species(r->id_products[i]);
        if ( r->products_ad_index[i] < 0) {
        r->active = 0;
        break;
        }
      }
      else r->products_ad_index[i] = -1;
    }
  }

  // count possible reactions for each species

  nactive_ps = 0;
  for (int m = 0; m < nlist_ps; m++) {
    OneReaction_PS *r = &rlist_ps[m];
    if (!r->active) continue;
    nactive_ps++;
  }

  memory->destroy(reactions_ps_list);
  memory->create(reactions_ps_list,nactive_ps,"surf_adsorb:reactions_ps_list");

  // allocate reusable scratch buffers used in PS_react()

  memory->destroy(nu_react);
  memory->destroy(nu_tau);
  memory->destroy(rxn_occur);
  memory->destroy(nu_last);
  memory->destroy(cur_state);
  nu_react = NULL;
  nu_tau = NULL;
  rxn_occur = NULL;
  nu_last = NULL;
  if (nactive_ps) {
    memory->create(nu_react,nactive_ps,"surf_adsorb:nu_react");
    memory->create(nu_tau,nactive_ps,"surf_adsorb:nu_tau");
    memory->create(rxn_occur,nactive_ps,"surf_adsorb:rxn_occur");
    memory->create(nu_last,nactive_ps,"surf_adsorb:nu_last");
  }
  memory->create(cur_state,nspecies_surf,"surf_adsorb:cur_state");

  int n = 0;

  for (int m = 0; m < nlist_ps; m++) {
    OneReaction_PS *r = &rlist_ps[m];
    if (!r->active) continue;
    reactions_ps_list[n] = m;
    n++;
  }
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorb::readfile_ps(char *fname)
{
  int n,n1,n2,eof;
  char line1[MAXLINE],line2[MAXLINE];
  char copy1[MAXLINE],copy2[MAXLINE];
  char *word;
  OneReaction_PS *r;

  // proc 0 opens file

  if (me == 0) {
    fp = fopen(fname,"r");
    if (fp == NULL) {
      char str[128];
      snprintf(str,sizeof(str),"Cannot open reaction file %s",fname);
      error->one(FLERR,str);
    }
  }

  // read reactions one at a time and store their info in rlist_ps

  while (1) {
    if (me == 0) eof = readone(line1,line2,n1,n2);
    MPI_Bcast(&eof,1,MPI_INT,0,world);
    if (eof) break;

    MPI_Bcast(&n1,1,MPI_INT,0,world);
    MPI_Bcast(&n2,1,MPI_INT,0,world);
    MPI_Bcast(line1,n1,MPI_CHAR,0,world);
    MPI_Bcast(line2,n2,MPI_CHAR,0,world);

    if (nlist_ps == maxlist_ps) {
      maxlist_ps += DELTALIST;
      rlist_ps = (OneReaction_PS *)
        memory->srealloc(rlist_ps,maxlist_ps*sizeof(OneReaction_PS),
                         "react/tce:rlist_ps");
      for (int i = nlist_ps; i < maxlist_ps; i++) {
        r = &rlist_ps[i];
        r->nreactant = r->nproduct = 0;
        r->nprod_g = r->nprod_g_tot = 0;
        r->id = NULL;
        r->id_reactants = new char*[MAXREACTANT_PS];
        r->id_products = new char*[MAXPRODUCT_PS];
        r->state_reactants = new char*[MAXREACTANT_PS];
        r->state_products = new char*[MAXPRODUCT_PS];
        r->part_reactants = new int[MAXREACTANT_PS];
        r->part_products = new int[MAXPRODUCT_PS];
        r->stoich_reactants = new int[MAXREACTANT_PS];
        r->stoich_products = new int[MAXPRODUCT_PS];
        r->reactants = new int[MAXREACTANT_PS];
        r->products = new int[MAXPRODUCT_PS];
        r->reactants_ad_index = new int[MAXREACTANT_PS];
        r->products_ad_index = new int[MAXPRODUCT_PS];
        r->coeff = new double[MAXCOEFF_PS];
        r->cmodel_ip = NOMODEL;
        r->cmodel_ip_flags = NULL;
        r->cmodel_ip_coeffs = NULL;
        r->cmodel_jp = NOMODEL;
        r->cmodel_jp_flags = NULL;
        r->cmodel_jp_coeffs = NULL;
      }
    }

    strcpy(copy1,line1);
    strcpy(copy2,line2);

    r = &rlist_ps[nlist_ps];
    r->index = n_PS_react;
    n_PS_react++;

    int side = 0;
    int species = 1;
    int start = 0;

    n = strlen(line1) - 1;
    r->id = new char[n+1];
    strncpy(r->id,line1,n);
    r->id[n] = '\0';

    word = strtok(line1," \t\n");

    while (1) {
      if (!word) {
        if (side == 0) {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Invalid reaction formula in file");
        }
        if (species) {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Invalid reaction formula in file");
        }
        break;
      }
      if (species) {
        species = 0;
        if (side == 0) {
          if (r->nreactant == MAXREACTANT_PS) {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Too many reactants in a reaction formula");
          }
          if (!valid_species_token(word)) {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Invalid species format in reaction file");
          }
          n = strlen(word) + 1;
          start = 0;
          r->part_reactants[r->nreactant] = 1;
          r->stoich_reactants[r->nreactant] = 1;
          if (word[n-2] != ')') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Specify the state of the reactants");
          }
          if (word[n-3] == 'c') {
            r->part_reactants[r->nreactant] = 0;
            n--;
          }
          if (word[n-3] != 's' && word[n-3] != 'b') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Only adsorbed and bulk species can be "
                       "reactants of an PS reaction");
          }
          if (isdigit(word[0])) {
            r->stoich_reactants[r->nreactant] = atoi(word);  //word[0] - '0';
            start=1;
          }
          r->id_reactants[r->nreactant] = new char[n-start-3]();
          strncpy(r->id_reactants[r->nreactant],&(word[start]),n-start-4);
          r->state_reactants[r->nreactant] = new char[1]();
          strncpy(r->state_reactants[r->nreactant],1+strstr(word,"("),1);
          r->nreactant++;
        } else {
          if (r->nproduct == MAXPRODUCT_PS) {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Too many products in a reaction formula");
          }

          if (!valid_species_token(word)) {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Invalid species format in reaction file");
          }
          n = strlen(word) + 1;
          start = 0;
          r->part_products[r->nproduct] = 1;
          r->stoich_products[r->nproduct] = 1;
          if (word[n-2] != ')') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Specify the state of the products");
          }
          if (word[n-3] == 'c') {
            r->part_products[r->nproduct] = 0;
            n--;
          }
          if (isdigit(word[0])) {
            r->stoich_products[r->nproduct] = atoi(word);  //word[0] - '0';
            start=1;
          }
          r->id_products[r->nproduct] = new char[n-start-3]();
          strncpy(r->id_products[r->nproduct],&(word[start]),n-start-4);
          r->state_products[r->nproduct] = new char[1]();
          strncpy(r->state_products[r->nproduct],1+strstr(word,"("),1);

          if(r->state_products[r->nproduct][0] == 'g')
            {
              r->nprod_g++;
              r->nprod_g_tot += r->stoich_products[r->nproduct];
            }

          r->nproduct++;
        }
      } else {
        species = 1;
        if (strcmp(word,"+") == 0) {
          word = strtok(NULL," \t\n");
          continue;
        }
        if (strcmp(word,"-->") != 0) {
          print_reaction(copy1,copy2);
          error->all(FLERR,"Invalid reaction formula in file");
        }
        side = 1;
      }
      word = strtok(NULL," \t\n");
    }

    // process 2nd line of reaction

    word = strtok(line2," \t\n");
    if (!word) {
      print_reaction(copy1,copy2);
      error->all(FLERR,"Invalid reaction type in file");
    }

    r->ncoeff = 0;

    if (strcmp(word,"DS")==0 || strcmp(word,"Ds")==0 ||
        strcmp(word,"dS")==0|| strcmp(word,"ds")==0) {
      r->type = DS;
    } else if (strcmp(word,"LH2") == 0 || strcmp(word,"Lh2") == 0 ||
               strcmp(word,"lH2") == 0 || strcmp(word,"lh2") == 0) {
      r->type = LH2;
    } else if (strcmp(word,"LH4") == 0 || strcmp(word,"Lh4") == 0 ||
               strcmp(word,"lH4") == 0 || strcmp(word,"lh4") == 0) {
      r->type = LH4;
    } else if (strcmp(word,"SB")==0 || strcmp(word,"Sb")==0 ||
               strcmp(word,"sB")==0|| strcmp(word,"sb")==0) {
      r->type = SB;
    } else {
      print_reaction(copy1,copy2);
      error->all(FLERR,"Invalid reaction type in file");
    }

    word = strtok(NULL," \t\n");
    if (!word) {
      print_reaction(copy1,copy2);
      error->all(FLERR,"Invalid reaction style in file");
    }
    if (word[0] == 'A' || word[0] == 'a') {r->style = ARRHENIUS;r->ncoeff += 3;}
    else if (word[0] == 'S' || word[0] == 's') {r->style = SIMPLE;r->ncoeff += 1;}
    else {
      print_reaction(copy1,copy2);
      error->all(FLERR,"Invalid reaction style in file");
    }

    for (int i = 0; i < r->ncoeff; i++) {
      word = strtok(NULL," \t\n");
      if (!word) {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction coefficients in file");
      }
      r->coeff[i] = input->numeric(FLERR,word);
    }

    word = strtok(NULL," \t\n");
    if (word) {
      print_reaction(copy1,copy2);
      error->all(FLERR,"Too many coefficients in a reaction formula");
    }

    // ERROR CHECKS
    // check that reactant/product counts are consistent with type

    if (r->nprod_g_tot > 2)
    {
      print_reaction(copy1,copy2);
      error->all(FLERR,"Number of gas phase products cannot be greater than 2");
    }

    switch (r->type) {

      case DS:
        {
          if (r->state_reactants[0][0] != 's') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"First reactant must be surface phase "
                       "in DS reaction");
            }

          if (r->state_products[0][0] != 'g') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"First product must be gas phase in DS reaction");
            }

          for (int i=1; i < r->nproduct; i++) {
            if (r->state_products[i][0] == 'g')
              {
                print_reaction(copy1,copy2);
                error->all(FLERR,"Gas phase species must be "
                           "first product in DS reaction");
              }
          }
          break;
        }

    case LH2:
      {
        if (r->state_reactants[0][0] != 's') {
          print_reaction(copy1,copy2);
          error->all(FLERR,"First reactant must be surface phase in "
                     "LH2 reaction");
        }

        if (r->state_products[0][0] != 'g') {
          print_reaction(copy1,copy2);
          error->all(FLERR,"First product must be gas phase in "
                     "LH2 reaction");
        }

        for (int i=1; i < r->nproduct; i++) {
          if (r->state_products[i][0] == 'g')
            {
              print_reaction(copy1,copy2);
              error->all(FLERR,"Gas phase species must be "
                         "first product in LH2 reaction");
            }
        }
        break;
      }

    case LH4:
      {
        if (r->state_reactants[0][0] != 's') {
          print_reaction(copy1,copy2);
          error->all(FLERR,"First reactant must be surface phase in "
                     "LH4 reaction");
        }

        if (r->state_products[0][0] != 's') {
          print_reaction(copy1,copy2);
          error->all(FLERR,"First product must be surface phase in "
                     "LH4 reaction");
        }
        break;
      }

    case SB:
      {
        if (r->state_reactants[0][0] != 'b') {
          print_reaction(copy1,copy2);
          error->all(FLERR,"First reactant must be bulk phase in SB reaction");
        }

        if (r->state_products[0][0] != 'g') {
          print_reaction(copy1,copy2);
          error->all(FLERR,"First product must be gas phase in SB reaction");
        }

        for (int i=1; i < r->nproduct; i++) {
          if (r->state_products[i][0] == 'g') {
            print_reaction(copy1,copy2);
            error->all(FLERR,"Gas phase species must be "
                       "first product in SB reaction");
          }
        }

        break;
      }
    }

    r->k_react = r->coeff[0];
    if (r->style == ARRHENIUS) r->k_react = r->k_react * pow(twall,r->coeff[1]) *
                                 exp(-r->coeff[2]/(twall));
    //nlist_ps++;

    // process 3rd line of reaction
    // NOTE: RIGHT HERE

    // nextra = # of extra lines to read in this reaction: 0,1,2
    // please add some code that computes nextra based on gas species count

    int nextra = r->nprod_g;

    // NOTE: END of ADDED CODE

    if (nextra == 0) {
      nlist_ps++;
      continue;
    }

    if (me == 0) eof = readextra(nextra,line1,line2,n1,n2);
    MPI_Bcast(&eof,1,MPI_INT,0,world);
    if (eof) error->all(FLERR,"Missing line(s) for collision model to use");

    MPI_Bcast(&n1,1,MPI_INT,0,world);
    MPI_Bcast(line1,n1,MPI_CHAR,0,world);
    if (nextra == 2) {
      MPI_Bcast(&n2,1,MPI_INT,0,world);
      MPI_Bcast(line2,n2,MPI_CHAR,0,world);
    }

    // process reactions for particles IP and JP, if they exist

    for (int m = 1; m <= nextra; m++) {
      int nwords;
      if (m == 1) nwords = input->count_words(line1);
      if (m == 2) nwords = input->count_words(line2);

      if (nwords == 0) {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction collide style in file");
      }

      // convert line into char **words
      // leave space for leading ID arg = "react_adsorb"
      // doesn't matter that all saved models will have same ID

      nwords++;
      char **words = new char*[nwords];
      words[0] = (char *) "react_adsorb";

      int narg = 1;
      if (m == 1) words[narg] = strtok(line1," \t\n");
      if (m == 2) words[narg] = strtok(line2," \t\n");
      narg++;

      while (narg < nwords) {
        words[narg] = strtok(NULL," \t\n");
        narg++;
      }

      // create an instance of a SurfCollide model
      // supported models are in enum above and in this if/then/else block

      int model,nflags,ncoeffs;
      int *flags = NULL;
      double *coeffs = NULL;
      SurfCollide *sc;

      if (strcmp(words[1],"none") == 0) {
        model = NOMODEL;
        nflags = ncoeffs = 0;
        sc = NULL;
      } else if (strcmp(words[1],"specular") == 0) {
        model = SPECULAR;
        nflags = 1;
        ncoeffs = 0;
        sc = new SurfCollideSpecular(sparta,nwords,words);
      } else if (strcmp(words[1],"diffuse") == 0) {
        model = DIFFUSE;
        nflags = 0;
        ncoeffs = 2;
        sc = new SurfCollideDiffuse(sparta,nwords,words);
      } else if (strcmp(words[1],"adiabatic") == 0) {
        model = ADIABATIC;
        nflags = ncoeffs = 0;
        sc = new SurfCollideAdiabatic(sparta,nwords,words);
      } else if (strcmp(words[1],"cll") == 0) {
        model = CLL;
        nflags = 1;
        ncoeffs = 6;
        sc = new SurfCollideCLL(sparta,nwords,words);
      } else if (strcmp(words[1],"td") == 0) {
        model = TD;
        nflags = 3;
        ncoeffs = 8;
        sc = new SurfCollideTD(sparta,nwords,words);
      } else if (strcmp(words[1],"impulsive") == 0) {
        model = IMPULSIVE;
        nflags = 4;
        ncoeffs = 11;
        sc = new SurfCollideImpulsive(sparta,nwords,words);
      } else {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Invalid reaction collide style in file");
      }

      delete [] words;

      // use parsing from SurfCollide instance to fill flags, coeffs

      if (nflags) flags = new int[nflags];
      if (ncoeffs) coeffs = new double[ncoeffs];
      if (model != NOMODEL) sc->flags_and_coeffs(flags,coeffs);

      // if first SurfCollide instance of a particular style, save in cmodels
      // else delete it

      if (cmodels[model] == NULL) cmodels[model] = sc;
      else delete sc;

      // populate reaction-specific collision model settings

      if (m == 1) {
        r->cmodel_ip = model;
        r->cmodel_ip_flags = flags;
        r->cmodel_ip_coeffs = coeffs;
      } else if (m == 2) {
        r->cmodel_jp = model;
        r->cmodel_jp_flags = flags;
        r->cmodel_jp_coeffs = coeffs;
      }
    }

    // if nextra == 2, check that IP and JP models are both defined or neither

    if (nextra == 2)
      if ((r->cmodel_ip == NOMODEL && r->cmodel_jp != NOMODEL) ||
          (r->cmodel_ip != NOMODEL && r->cmodel_jp == NOMODEL)) {
        print_reaction(copy1,copy2);
        error->all(FLERR,"Both or neither collide styles must be defined");
      }

    // increment reaction count

    nlist_ps++;
  }

  if (me == 0) fclose(fp);
}

/* ----------------------------------------------------------------------
   perform on-surf reactions for one face or one surf element
   isurf = 0 to 5 for box faces
   isurf >= 0 for line or tri index in Surf::lines/tris
     isurf is valid for eithersurf distribution = all or distributed
   isc = index of SurfCollide model for isurf
   invoked once per Nsync steps
------------------------------------------------------------------------- */

void SurfReactAdsorb::PS_react(int isurf, int isc, double *norm)
{
  if (nactive_ps == 0) return;

  double fnum = update->fnum;
  double factor = fnum * weight[isurf] / area[isurf];
  double ms_inv = factor/max_cover;

  int pid;
  Particle::OnePart *p;

  OneReaction_PS *r;

  for (int i = 0; i < nactive_ps; i++) {
    r = &rlist_ps[reactions_ps_list[i]];
    //int react_num = r->index;
    rxn_occur[i] = 1;

    for (int j=0; j<r->nreactant; j++) {
      if (r->state_reactants[j][0] == 's') {
        if (species_state[isurf][r->reactants_ad_index[j]] < r->stoich_reactants[j]) rxn_occur[i] = 0;
      }
    }
    //if (rxn_occur[i]) tau[isurf][react_num] += update->dt;
    if (rxn_occur[i] && tau[isurf][i] > TAU_PENDING)
      tau[isurf][i] += update->dt*nsync;
  }

  // the rates follow the current surface state: the state at the last
  //   sync plus the changes of the events so far, species_delta, which
  //   PS_chemistry() calls this with zeroed and only this proc changes;
  //   else the events of one interval are not limited by the adsorbed
  //   particles, and a rate k with k*dt*nsync > 1 desorbs more of them
  //   than there are

  for (int i = 0; i < nactive_ps; i++) nu_last[i] = 0.0;

  while (1) {
    long int sum_nu_tau = 0;

    int cur_total = 0;
    for (int k = 0; k < nspecies_surf; k++) {
      cur_state[k] = species_state[isurf][k] + species_delta[isurf][k];
      cur_total += cur_state[k];
    }

    for (int i = 0; i < nactive_ps; i++) {
      nu_react[i] = 0.0;
      nu_tau[i] = 0;
      if (rxn_occur[i]) {
        r = &rlist_ps[reactions_ps_list[i]];
        //int react_num = r->index;

        nu_react[i] = r->k_react;

        if (r->type == SB) {
          double surf_cover = cur_total * ms_inv;
          nu_react[i] *= pow((1-surf_cover),r->stoich_reactants[0]);
        } else {
          int factor_pow = -1;
          for (int j=0; j<r->nreactant; j++) {
          if (r->state_reactants[j][0] == 's') {
            factor_pow += r->stoich_reactants[j];
            if (r->part_reactants[j] == 0) {
              nu_react[i] *= stoich_pow(cur_total,r->stoich_reactants[j]);
            } else {
              nu_react[i] *= stoich_pow(cur_state[r->reactants_ad_index[j]],
                                        r->stoich_reactants[j]);
            }
          }
        }


        nu_react[i] *= pow(ms_inv,factor_pow);
        }

        /*
        for (int j=0; j<r->nreactant; j++) {
          nu_react[i] *=
            stoich_pow(species_state[isurf][r->reactants_ad_index[j]],
                       r->stoich_reactants[j]);
          factor_pow += r->stoich_reactants[j];
        }
        */

        // a reaction whose reactants are used up (or whose rate is <= 0,
        //   e.g. SB at full coverage) has no events; its clock waits
        //   until its rate is positive again and restarts then with a
        //   fresh exponential waiting time at the new rate, else the next
        //   adsorbed particles react at once for the time that passed
        //   without them
        // a rate that turns positive in a later interval counts from its
        //   start, as for a reaction that never stopped
        // nu_last = -1 marks a reaction that ran out in this call

        if (nu_react[i] <= 0.0) {
          nu_react[i] = 0.0;
          tau[isurf][i] = TAU_PENDING;
          if (nu_last[i] > 0.0) nu_last[i] = -1.0;
        } else {
          if (tau[isurf][i] <= TAU_PENDING)
            tau[isurf][i] = (nu_last[i] < 0.0 ? 0.0 : update->dt*nsync) +
              (1.0 + log(random->uniform()))/nu_react[i];
          nu_last[i] = nu_react[i];
        }

        //nu_tau[i] = MAX(floor(nu_react[i] * tau[isurf][react_num]),0);
        nu_tau[i] = MAX(floor(nu_react[i] * tau[isurf][i]),0);
        sum_nu_tau += nu_tau[i];
      }
    }


    if (sum_nu_tau == 0) break;

    double sum_inv = 1.0/sum_nu_tau;
    double random_prob = random->uniform();
    double react_prob = 0.0;
    int check_break = 0;

    int m,ireaction;

    for (int i = 0; i < nactive_ps; i++) {
      react_prob += nu_tau[i]*sum_inv;
      if (react_prob > random_prob) {
        check_break++;

        r = &rlist_ps[reactions_ps_list[i]];
        //int react_num = r->index;

        // if computes which tally on-surface reactions exist:
        //   invoke them here so can be tallied on a per-surf basis
        //   Update::run() does same thing for gas/surf reactions
        // pass 1st arg = 0.0 to surf_tally() since on-surf reactions
        //   are at the end of the current timestep

        nsingle++;
        ireaction = nlist_gs + reactions_ps_list[i];
        tally_single[ireaction]++;
        // for box faces, isurf = face index and computes are boundary computes

        if (ncompute_tally) {
          if (mode == FACE)
            for (m = 0; m < ncompute_tally; m++)
              clist_active[m]->boundary_tally(0.0,isurf,domain->bflag[isurf],
                                              ireaction+1,NULL,NULL,NULL);
          else
            for (m = 0; m < ncompute_tally; m++)
              clist_active[m]->surf_tally(0.0,isurf,-1,ireaction+1,NULL,NULL,NULL);
        }

        // update tau

        double t = -log(random->uniform())/nu_react[i];
        //tau[isurf][react_num] -= t;
        tau[isurf][i] -= t;

        for (int j=0;j<r->nreactant;j++) {
          if (r->part_reactants[j] == 1) {
            switch(r->state_reactants[j][0]) {
            case 's':
              {
                species_delta[isurf][r->reactants_ad_index[j]] -=
                  r->stoich_reactants[j];
              }
            case 'g': {}
            case 'b': {}
            }
          }
        }

        for (int j=0;j<r->nproduct;j++) {
          if (r->part_products[j] == 1) {
            switch(r->state_products[j][0]) {
            case 's':
              {
                species_delta[isurf][r->products_ad_index[j]] +=
                  r->stoich_products[j];
              }
            case 'g': {}
            case 'b': {}
            }
          }
        }

        // for each reaction, post-reaction velocities must be set
        // if NOMODEL then SC instance associated with surf/face sets vels
        // else SC style created when PS file was read sets velocities
        // calls to add_particle(), followed by add_particle_mine()
        //   for add_particle() use dummy icell = 0, will be reset later
        //   add_particle_mine() copies new particle to mypart list,
        //     with the ID of the surf element it desorbs from,
        //     then removes it from Particle class
        //   concatenated mypart list is processed in PS_chemistry()
        //   added particle's grid cells are identified by owning procs
        // the particle desorbs at a random time in the current timestep,
        //   but is added only at its end, and counted from then on, so
        //   in its first move it catches up the rest of this timestep and
        //   moves the full next one: dtremain = dt + uniform fraction of dt
        // this way the time it spends in the gas, as counted at the end of
        //   each timestep, is on average its true time of flight

        switch (r->type) {

        case DS:
          {
            double x[3],v[3];

            pid = MAXSMALLINT*random->uniform();
            random_point(isurf,x);
            v[0] = v[1] = v[2] = 0.0;

            particle->add_particle(pid,r->products[0],0,x,v,0.0,0.0);
            p = &particle->particles[particle->nlocal-1];
            p->dtremain = update->dt*(1.0 + random->uniform());

            SurfCollide *scatter;
            if (r->cmodel_ip != NOMODEL) {
              scatter = cmodels[r->cmodel_ip];
              scatter->wrapper(p,norm,r->cmodel_ip_flags,r->cmodel_ip_coeffs);
            } else {
              scatter = surf->sc[isc];
              scatter->persurf_wrapper(p,norm,isurf);
            }

            add_particle_mine(p,isurf,scatter);
            particle->nlocal--;

            break;
          }

        case LH2:
          {
            double x[3],v[3];

            pid = MAXSMALLINT*random->uniform();
            random_point(isurf,x);
            v[0] = v[1] = v[2] = 0.0;

            particle->add_particle(pid,r->products[0],0,x,v,0.0,0.0);
            p = &particle->particles[particle->nlocal-1];
            p->dtremain = update->dt*(1.0 + random->uniform());

            SurfCollide *scatter;
            if (r->cmodel_ip != NOMODEL) {
              scatter = cmodels[r->cmodel_ip];
              scatter->wrapper(p,norm,r->cmodel_ip_flags,r->cmodel_ip_coeffs);
            } else {
              scatter = surf->sc[isc];
              scatter->persurf_wrapper(p,norm,isurf);
            }

            add_particle_mine(p,isurf,scatter);
            particle->nlocal--;

            break;
          }

        case LH4:
          {
            break;
          }

        case SB:
          {
            double x[3],v[3];

            pid = MAXSMALLINT*random->uniform();
            random_point(isurf,x);
            v[0] = v[1] = v[2] = 0.0;

            particle->add_particle(pid,r->products[0],0,x,v,0.0,0.0);
            p = &particle->particles[particle->nlocal-1];
            p->dtremain = update->dt*(1.0 + random->uniform());

            SurfCollide *scatter;
            if (r->cmodel_ip != NOMODEL) {
              scatter = cmodels[r->cmodel_ip];
              scatter->wrapper(p,norm,r->cmodel_ip_flags,r->cmodel_ip_coeffs);
            } else {
              scatter = surf->sc[isc];
              scatter->persurf_wrapper(p,norm,isurf);
            }

            add_particle_mine(p,isurf,scatter);
            particle->nlocal--;

            break;
          }
        }

        break;
      }
    }
  }
}

/* ----------------------------------------------------------------------
   wall temperatures for Modify::update_custom() of product k (0 = ip,
     1 = jp, species isp) of GS reaction index reaction (1 to N) that
     reset the products' velocities
   temp = that of the product's collision model, twall for a model
     without one (specular, adiabatic) or none
   tvib = -1 if the model set the levels of several vib modes (cll)
   jp is scattered with the model of ip if it is the 2nd particle of a
     product with stoichiometry 2, else with the model of jp, as in react()
------------------------------------------------------------------------- */

void SurfReactAdsorb::product_temp(int reaction, int k, int isp,
                                   double &temp, double &tvib)
{
  OneReaction_GS *r = &rlist_gs[reaction-1];

  int jslot = 0;
  if (k == 1) {
    if (r->type == DA) {
      int ngas = 0;
      for (int j = 1; j < r->nproduct; j++)
        if (r->state_products[j][0] == 'g') ngas++;
      if (ngas > 1) jslot = 1;
    } else if (r->type == CI) {
      if (r->stoich_products[0] != 2) jslot = 1;
    }
  }

  int model = jslot ? r->cmodel_jp : r->cmodel_ip;
  double *coeffs = jslot ? r->cmodel_jp_coeffs : r->cmodel_ip_coeffs;

  temp = twall;
  if (model == DIFFUSE || model == CLL || model == TD || model == IMPULSIVE)
    temp = coeffs[0];
  tvib = temp;

  if (model == CLL && collide && collide->vibstyle == VIB_DISCRETE &&
      particle->species[isp].vibdof > 2 &&
      particle->find_custom((char *) "vibmode") >= 0) tvib = -1.0;
}

/* ----------------------------------------------------------------------
   add new particle P to mypart list
   isurf = box face or index of the surf element P desorbs from,
     stored as the surf ID, since the proc that adds P may index
     distributed surfs differently
   scatter = SurfCollide model that set P's velocity and internal energies,
     its wall temperature is stored for Modify::update_custom(),
     twall if the model has none, e.g. specular or adiabatic
------------------------------------------------------------------------- */

void SurfReactAdsorb::add_particle_mine(Particle::OnePart *p, int isurf,
                                        SurfCollide *scatter)
{
  if (npart == maxmypart) {
    maxmypart += DELTA_PART;
    mypart = (AddParticle *)
      memory->srealloc(mypart,maxmypart*sizeof(AddParticle),"sr_adsorb:mypart");
  }

  mypart[npart].id = p->id;
  mypart[npart].ispecies = p->ispecies;
  memcpy(mypart[npart].x,p->x,3*sizeof(double));
  memcpy(mypart[npart].v,p->v,3*sizeof(double));
  mypart[npart].erot = p->erot;
  mypart[npart].evib = p->evib;
  mypart[npart].dtremain = p->dtremain;
  double temp = scatter->current_tsurf();
  mypart[npart].temp = (temp > 0.0) ? temp : twall;

  // vib mode levels the collision model set, e.g. cll with several modes

  mypart[npart].nlevel = 0;
  if (scatter->levels_set()) {
    int index_vibmode = particle->find_custom((char *) "vibmode");
    int *levels = particle->eiarray[particle->ewhich[index_vibmode]]
      [p - particle->particles];
    int nmode = particle->species[p->ispecies].nvibmode;
    mypart[npart].nlevel = nmode;
    for (int imode = 0; imode < nmode; imode++)
      mypart[npart].level[imode] = levels[imode];
  }
  if (mode == FACE) mypart[npart].surfid = 0;
  else if (domain->dimension == 3) mypart[npart].surfid = surf->tris[isurf].id;
  else mypart[npart].surfid = surf->lines[isurf].id;
  npart++;
}

/* ---------------------------------------------------------------------- */

/*
void SurfReactAdsorb::energy_barrier_scatter(Particle::OnePart *p, double *norm,
                                             double barrier_cos_pow,
                                             double sigma1, double sigma2)
{
  Particle::Species *species = particle->species;
  double tangent1[3],tangent2[3];
  int ispecies = p->ispecies;

  double *v = p->v;
  double mass = species[ispecies].mass;
  double E_i = 0.5 * mass * MathExtra::lensq3(v);

  double E_t = update->boltz*(twall+sigma2) + sigma1*E_i;
  double E_n = E_t + update->boltz*twall*0.5*(barrier_cos_pow-1);
  double vrm_n = sqrt(2.0*E_n / mass);
  double vrm_t = sqrt(2.0*E_t / mass);
  double vperp = vrm_n * sqrt(-log(random->uniform()));

  double theta = MY_2PI * random->uniform();
  double vtangent = vrm_t * sqrt(-log(random->uniform()));
  double vtan1 = vtangent * sin(theta);
  double vtan2 = vtangent * cos(theta);

  double dot = MathExtra::dot3(v,norm);

  tangent1[0] = v[0] - dot*norm[0];
  tangent1[1] = v[1] - dot*norm[1];
  tangent1[2] = v[2] - dot*norm[2];

  if (MathExtra::lensq3(tangent1) == 0.0) {
    tangent2[0] = random->uniform();
    tangent2[1] = random->uniform();
    tangent2[2] = random->uniform();
    MathExtra::cross3(norm,tangent2,tangent1);
  }

  MathExtra::norm3(tangent1);
  MathExtra::cross3(norm,tangent1,tangent2);

  v[0] = vperp*norm[0] + vtan1*tangent1[0] + vtan2*tangent2[0];
  v[1] = vperp*norm[1] + vtan1*tangent1[1] + vtan2*tangent2[1];
  v[2] = vperp*norm[2] + vtan1*tangent1[2] + vtan2*tangent2[2];

  p->erot = particle->erot(ispecies,twall,random);
  p->evib = particle->evib(ispecies,twall,random);
}
*/

/* ---------------------------------------------------------------------- */

/*
void SurfReactAdsorb::non_thermal_scatter(Particle::OnePart *p, double *norm,
                                          double NT_alpha, double NT_u0_a,
                                          double NT_u0_b, double NT_barrier)
{
  Particle::Species *species = particle->species;
  double tangent1[3],tangent2[3];
  int ispecies = p->ispecies;

  double *v = p->v;
  double mass = species[ispecies].mass;

  double dot = MathExtra::dot3(v,norm);

  tangent1[0] = v[0] - dot*norm[0];
  tangent1[1] = v[1] - dot*norm[1];
  tangent1[2] = v[2] - dot*norm[2];

  if (MathExtra::lensq3(tangent1) == 0.0) {
    tangent2[0] = random->uniform();
    tangent2[1] = random->uniform();
    tangent2[2] = random->uniform();
    MathExtra::cross3(norm,tangent2,tangent1);
  }

  MathExtra::norm3(tangent1);
  MathExtra::cross3(norm,tangent1,tangent2);

  double NT_u0 = NT_u0_a*twall + NT_u0_b;
  double NT_alpha_sq = NT_alpha * NT_alpha;

  double vrm_n = sqrt(2.0*update->boltz * (twall + NT_barrier) / mass);
  double vrm_t = sqrt(2.0*update->boltz * twall / mass);

  double NT_vf_max = 0.5 * (NT_u0 + sqrt(NT_u0*NT_u0 + 6*NT_alpha_sq));
  double NT_f_max = NT_vf_max*NT_vf_max*NT_vf_max *
    exp(-(NT_vf_max - NT_u0)*(NT_vf_max - NT_u0)/(NT_alpha_sq));

  double P = 0, NT_vf_mag;
  while (random->uniform() > P) {
    NT_vf_mag = NT_vf_max + 3 * NT_alpha * ( 2 * random->uniform() - 1 );
    P = NT_vf_mag*NT_vf_mag*NT_vf_mag/(NT_f_max) *
      exp(-(NT_vf_mag - NT_u0)*(NT_vf_mag - NT_u0)/(NT_alpha_sq));
  }

  double NT_phi = MY_2PI * random->uniform();
  double NT_theta = atan2(vrm_t * sqrt(-log(random->uniform())),vrm_n *
                          sqrt(-log(random->uniform())));

  double vperp = NT_vf_mag * cos(NT_theta);
  double vtan1 = NT_vf_mag * sin(NT_theta) * cos(NT_phi);
  double vtan2 = NT_vf_mag * sin(NT_theta) * sin(NT_phi);

  v[0] = vperp*norm[0] + vtan1*tangent1[0] + vtan2*tangent2[0];
  v[1] = vperp*norm[1] + vtan1*tangent1[1] + vtan2*tangent2[1];
  v[2] = vperp*norm[2] + vtan1*tangent1[2] + vtan2*tangent2[2];

  p->erot = particle->erot(ispecies,twall,random);
  p->evib = particle->evib(ispecies,twall,random);
}
*/

/* ---------------------------------------------------------------------- */

/*
void SurfReactAdsorb::cll(Particle::OnePart *p, double *norm, double acc_n,
                          double acc_t, double eccen)
{
  // cll reflection
  // vrm = most probable speed of species, eqns (4.1) and (4.7)
  // vperp = velocity component perpendicular to surface along norm, eqn (12.3)
  // vtan12 = 2 velocity components tangential to surface
  // tangent1 = component of particle v tangential to surface,
  //   check if tangent1 = 0 (normal collision), set randomly
  // tangent2 = norm x tangent1 = orthogonal tangential direction
  // tangent12 are both unit vectors

  Particle::Species *species = particle->species;
  double tangent1[3],tangent2[3];
  int ispecies = p->ispecies;

  double *v = p->v;
  double dot = MathExtra::dot3(v,norm);
  double tan = sqrt(MathExtra::lensq3(v) - dot*dot);

  tangent1[0] = v[0] - dot*norm[0];
  tangent1[1] = v[1] - dot*norm[1];
  tangent1[2] = v[2] - dot*norm[2];

  if (MathExtra::lensq3(tangent1) == 0.0) {
    tangent2[0] = random->uniform();
    tangent2[1] = random->uniform();
    tangent2[2] = random->uniform();
    MathExtra::cross3(norm,tangent2,tangent1);
  }

  MathExtra::norm3(tangent1);
  MathExtra::cross3(norm,tangent1,tangent2);

  double tan1 = MathExtra::dot3(v,tangent1);
  double vrm = sqrt(2.0*update->boltz * twall / species[ispecies].mass);

  // CLL model normal velocity

  double r_1 = sqrt(-acc_n*log(random->uniform()));
  double theta_1 = MY_2PI * random->uniform();
  double dot_norm = fabs(dot/vrm) * sqrt(1-acc_n);
  double vperp = vrm * sqrt( r_1*r_1 + dot_norm*dot_norm +
                             2*r_1*dot_norm*cos(theta_1) );

  // CLL model tangential velocities

  double r_2 = sqrt(-acc_t*log(random->uniform()));
  double theta_2 = MY_2PI * random->uniform();
  double vtangent = fabs(tan/vrm) * sqrt(1-acc_t);
  double vtan1 = vrm * (vtangent + r_2*cos(theta_2));
  double vtan2 = vrm * r_2 * sin(theta_2);

  int pflag = 0;
  if (eccen >= 0 && eccen < 1) pflag = 1;

  if (pflag) {
    double tan2 = MathExtra::dot3(v,tangent2);
    double theta_i, phi_i, psi_i, theta_f, phi_f, psi_f, cos_beta;

    theta_i = acos(dot/sqrt(MathExtra::lensq3(v)));
    psi_i = acos(dot*dot/MathExtra::lensq3(v));
    phi_i = atan2(tan2,tan1);

    double v_mag = sqrt(vperp*vperp + vtan1*vtan1 + vtan2*vtan2);

    double P = 0;
    while (random->uniform() > P) {
      phi_f = MY_2PI*random->uniform();
      psi_f = acos(1-random->uniform());
      cos_beta =  cos(psi_i)*cos(psi_f) + sin(psi_i)*sin(psi_f) *
        cos(phi_i - phi_f);
      P = (1-eccen)/(1-eccen*cos_beta);
    }

    theta_f = acos(sqrt(cos(psi_f)));

    vperp = v_mag * cos(theta_f);
    vtan1 = v_mag * sin(theta_f) * cos(phi_f);
    vtan2 = v_mag * sin(theta_f) * sin(phi_f);
  }

  v[0] = vperp*norm[0] + vtan1*tangent1[0] + vtan2*tangent2[0];
  v[1] = vperp*norm[1] + vtan1*tangent1[1] + vtan2*tangent2[1];
  v[2] = vperp*norm[2] + vtan1*tangent1[2] + vtan2*tangent2[2];

  p->erot = particle->erot(ispecies,twall,random);
  p->evib = particle->evib(ispecies,twall,random);
}
*/

/* ----------------------------------------------------------------------
   pick a random point X on a face or surf
   for face: isurf = 0 to 5 inclusive for which face
   for surf: isurf = index to line or triangle
   return X
------------------------------------------------------------------------- */

void SurfReactAdsorb::random_point(int isurf, double *x)
{
  if (mode == FACE) {
    double *lo = domain->boxlo;
    double *hi = domain->boxhi;
    double rand1 = random->uniform();
    double rand2 = random->uniform();

    // axisymmetric: points on an x face are uniform over the annulus,
    //   so the radius y is sampled with density proportional to y

    if (domain->axisymmetric && (isurf == XLO || isurf == XHI) && hi[1] != lo[1])
      rand1 = (sqrt(lo[1]*lo[1] + rand1*(hi[1]*hi[1]-lo[1]*lo[1])) - lo[1]) /
        (hi[1]-lo[1]);

    switch (isurf) {
    case XLO:
      {
        x[0] = lo[0];
        x[1] = lo[1] + rand1 * (hi[1] - lo[1]);
        x[2] = lo[2] + rand2 * (hi[2] - lo[2]);
        break;
      }

    case XHI:
      {
        x[0] = hi[0];
        x[1] = lo[1] + rand1 * (hi[1] - lo[1]);
        x[2] = lo[2] + rand2 * (hi[2] - lo[2]);
        break;
      }

    case YLO:
      {
        x[0] = lo[0] + rand2 * (hi[0] - lo[0]);
        x[1] = lo[1];
        x[2] = lo[2] + rand1 * (hi[2] - lo[2]);
        break;
      }

    case YHI:
      {
        x[0] = lo[0] + rand2 * (hi[0] - lo[0]);
        x[1] = hi[1];
        x[2] = lo[2] + rand1 * (hi[2] - lo[2]);
        break;
      }

    case ZLO:
      {
        x[0] = lo[0] + rand1 * (hi[0] - lo[0]);
        x[1] = lo[1] + rand2 * (hi[1] - lo[1]);
        x[2] = lo[2];
        break;
      }

    case ZHI:
      {
        x[0] = lo[0] + rand1 * (hi[0] - lo[0]);
        x[1] = lo[1] + rand2 * (hi[1] - lo[1]);
        x[2] = hi[2];
        break;
      }
    }

    if (domain->dimension == 2) x[2] = 0.0;

  } else if (mode == SURF) {
    if (domain->dimension == 2) {
      Surf::Line *lines = surf->lines;
      double *p1,*p2;
      double rand = random->uniform();

      p1 = lines[isurf].p1;
      p2 = lines[isurf].p2;

      // axisymmetric: uniform over the band the line sweeps (density
      //   proportional to the radius), as fix emit/surf samples it

      if (domain->axisymmetric && p1[1] != p2[1])
        rand = (sqrt(p1[1]*p1[1] + rand*(p2[1]*p2[1]-p1[1]*p1[1])) - p1[1]) /
          (p2[1]-p1[1]);

      x[0] = p1[0] + rand * (p2[0] - p1[0]);
      x[1] = p1[1] + rand * (p2[1] - p1[1]);
      x[2] = 0.0;

    } else if (domain->dimension == 3) {
      // NOTE: to avoid sqrt() could use 2 uniform RNs: r1,r2
      // if r1+r2 > 1 then r1 = 1-r1, r2 = 1-r2
      // x[i] = p1[i] + r1*(p2[i]-p1[i]) + r2*(p3[i]-p1[i])

      Surf::Tri *tris = surf->tris;
      double *p1,*p2,*p3;
      double rand1 = sqrt(random->uniform());
      double rand2 = random->uniform();
      double factor1 = 1-rand1;
      double factor2 = rand1*(1-rand2);
      double factor3 = rand1*rand2;

      p1 = tris[isurf].p1;
      p2 = tris[isurf].p2;
      p3 = tris[isurf].p3;

      x[0] = factor1 * p1[0] + factor2 * p2[0] + factor3 * p3[0];
      x[1] = factor1 * p1[1] + factor2 * p2[1] + factor3 * p3[1];
      x[2] = factor1 * p1[2] + factor2 * p2[2] + factor3 * p3[2];
    }
  }

  /*
  switch(element) {

  case GRID: {
    Grid::ChildCell *cells = grid->cells;
    double rand1 = random->uniform();
    double rand2 = random->uniform();
    double *lo = cells[ielem].lo;
    double *hi = cells[ielem].hi;

    double d_beam = 1.5e-3;
    double theta_beam = 45 * MY_PI /180;

    double rand_r = sqrt(random->uniform());
    double rand_angle = MY_2PI * random->uniform();

    double x_strike = 0.0;
    double y_strike = 0.0;
    double z_strike = 0.0;

    x[0] = x_strike ;
    x[1] = y_strike + 0.5 * d_beam / cos(theta_beam) * rand_r * cos(rand_angle);
    x[2] = z_strike + 0.5 * d_beam * rand_r * sin(rand_angle);
    break;
  }

  case LINE: {
    Surf::Line *lines = surf->lines;
    double *p1,*p2;
    double rand = random->uniform();

    p1 = lines[ielem].p1;
    p2 = lines[ielem].p2;

    x[0] = p1[0] + rand * (p2[0] - p1[0]);
    x[1] = p1[1] + rand * (p2[1] - p1[1]);
    x[2] = 0.0;
    break;
  }

  case TRI: {
    Surf::Tri *tris = surf->tris;
    double *p1,*p2,*p3;
    double rand1 = sqrt(random->uniform());
    double rand2 = random->uniform();
    double factor1 = 1-rand1;
    double factor2 = rand1*(1-rand2);
    double factor3 = rand1*rand2;

    p1 = tris[ielem].p1;
    p2 = tris[ielem].p2;
    p3 = tris[ielem].p3;

    x[0] = factor1 * p1[0] + factor2 * p2[0] + factor3 * p3[0];
    x[1] = factor1 * p1[1] + factor2 * p2[1] + factor3 * p3[1];
    x[2] = factor1 * p1[2] + factor2 * p2[2] + factor3 * p3[2];

    break;
  }
  }
  */
}

/* ---------------------------------------------------------------------- */

/*
int SurfReactAdsorb::find_cell(int isurf, double *x)
{
  int value = -1;
  switch(element) {

  case GRID: {
    value = ielem;
    break;
  }

  case LINE: {
    Surf::Line *lines = surf->lines;
    Grid::ChildCell *cells = grid->cells;
    for (int icell=0; icell<lines[ielem].ncell; icell++) {
      Grid::ChildCell *cell = &cells[lines[ielem].cell_list[icell]];
      if (x[0] <= cell->hi[0] && x[0] >= cell->lo[0] &&
          x[1] <= cell->hi[1] && x[1] >= cell->lo[1]) {
        value = icell;
        break;
      }
    }
    if (value == -1)
      error->all(FLERR,"Cell corresponding to the surface element was not found");
    break;
  }

  case TRI: {
    Surf::Tri *tris = surf->tris;
    Grid::ChildCell *cells = grid->cells;
    for (int icell=0; icell<tris[ielem].ncell; icell++) {
      Grid::ChildCell *cell = &cells[tris[ielem].cell_list[icell]];
      if (x[0] <= cell->hi[0] && x[0] >= cell->lo[0] &&
          x[1] <= cell->hi[1] && x[1] >= cell->lo[1] &&
          x[2] <= cell->hi[2] && x[2] >= cell->lo[2])  {
        value = icell;
        break;
      }
    }
    if (value == -1)
      error->all(FLERR,"Cell corresponding to the surface element is not found");
    break;
  }
  }

  return value;
}
*/

/* ---------------------------------------------------------------------- */

double SurfReactAdsorb::stoich_pow(int base, int pow)
{
  double value = 0.0;
  switch (pow) {

  case 0: {
    value = 1.0;
    break;
  }

  case 1: {
    if (base >= pow) value = double(base);
    break;
  }

  case 2: {
    if (base >= pow) value = 0.5*base*(base-1);
    break;
  }

  case 3: {
    if (base >= pow) value = 0.5*THIRD*base*(base-1)*(base-2);
    break;
  }

  case 4: {
    if (base >= pow) value = 0.125*THIRD*base*(base-1)*(base-2)*(base-3);
    break;
  }

  case 5: {
    if (base >= pow) value = 0.025*THIRD*base*(base-1)*(base-2)*(base-3)*(base-4);
    break;
  }

  case 6: {
    if (base >= pow)
      value = 0.0125*THIRD*THIRD*base*(base-1)*(base-2)*(base-3)*
        (base-4)*(base-5);
    break;
  }
  }

  return value;
}

/* ----------------------------------------------------------------------
   return index of ID in list of species IDs
   return -1 if not found
------------------------------------------------------------------------- */

int SurfReactAdsorb::find_surf_species(char *id)
{
  for (int i = 0; i < nspecies_surf; i++)
    if (strcmp(id,species_surf[i]) == 0) return i;
  return -1;
}

/* ----------------------------------------------------------------------
   read one reaction from file
   just first 2 lines, any extra are read by readextra()
   reaction = 2 lines of length n1 and n2
   return 1 if end-of-file, else return 0
------------------------------------------------------------------------- */

int SurfReactAdsorb::readone(char *line1, char *line2, int &n1, int &n2)
{
  char *eof;
  while ((eof = fgets(line1,MAXLINE,fp))) {
    int pre = strspn(line1," \t\n");
    if (pre == strlen(line1) || line1[pre] == '#') continue;
    eof = fgets(line2,MAXLINE,fp);
    if (!eof) break;
    n1 = strlen(line1) + 1;
    n2 = strlen(line2) + 1;
    return 0;
  }

  return 1;
}

/* ----------------------------------------------------------------------
   read nextra lines of a reaction, for surf collide models
   nextra = # of extra lines = 1 or 2
   line1 and line2 are extra lines of length n1 and n2
   return 1 if end-of-file, else return 0
------------------------------------------------------------------------- */

int SurfReactAdsorb::readextra(int nextra, char *line1, char *line2,
                               int &n1, int &n2)
{
  char *eof = fgets(line1,MAXLINE,fp);
  if (!eof) return 1;
  n1 = strlen(line1) + 1;

  if (nextra == 2) {
    eof = fgets(line2,MAXLINE,fp);
    if (!eof) return 1;
    n2 = strlen(line2) + 1;
  }

  return 0;
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorb::print_reaction(char *line1, char *line2)
{
  if (me) return;
  printf("Bad reaction format:\n");
  printf("%s%s",line1,line2);
};
