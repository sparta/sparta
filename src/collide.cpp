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
#include "collide.h"
#include "particle.h"
#include "mixture.h"
#include "update.h"
#include "grid.h"
#include "domain.h"
#include "comm.h"
#include "react.h"
#include "modify.h"
#include "fix.h"
#include "fix_ambipolar.h"
#include "compute.h"
#include "random_mars.h"
#include "random_knuth.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;

enum{NONE,DISCRETE,SMOOTH};       // several files  (NOTE: change order)
enum{PKEEP,PINSERT,PDONE,PDISCARD,PENTRY,PEXIT,PSURF};   // several files

#define DELTAGRID 1000            // must be bigger than split cells per cell
#define DELTADELETE 1024
#define DELTAELECTRON 128

#define BIG 1.0e20

// return 1 if two particles are at the same point, e.g. a clone and its original

static inline int zero_distance(const double *x, const double *y)
{
  return x[0] == y[0] && x[1] == y[1] && x[2] == y[2];
}

/* ---------------------------------------------------------------------- */

Collide::Collide(SPARTA *sparta, int, char **arg) : Pointers(sparta)
{
  int n = strlen(arg[0]) + 1;
  style = new char[n];
  strcpy(style,arg[0]);

  n = strlen(arg[1]) + 1;
  mixID = new char[n];
  strcpy(mixID,arg[1]);

  random = new RanKnuth(update->ranmaster->uniform());
  double seed = update->ranmaster->uniform();
  random->reset(seed,comm->me,100);

  ngroups = 0;

  npmax = 0;
  plist = NULL;
  p2g = NULL;

  subcellflag = 0;
  subcell_id = NULL;
  subcell_count = NULL;
  subcell_first = NULL;
  subcell_next = NULL;
  subcell_ring = NULL;

  nglocal = nglocalmax = 0;

  ngroup = NULL;
  maxgroup = NULL;
  glist = NULL;
  gpair = NULL;

  maxdelete = 0;
  dellist = NULL;

  vre_first = 1;
  vre_start = 1;
  vre_every = 0;
  remainflag = 1;
  remainflag_last = 1;
  vremax = NULL;
  vremax_initial = NULL;
  remain = NULL;
  species2group_last = NULL;
  nspecies_last = 0;
  rotstyle = SMOOTH;
  vibstyle = NONE;
  nearcp = 0;
  nearlimit = 10;
  mcflag = 0;

  recomb_ijflag = NULL;

  ambiflag = 0;
  ions = NULL;
  maxelectron = 0;
  elist = NULL;
  elist_part = NULL;

  // used if near-neighbor model is invoked

  max_nn = 1;
  memory->create(nn_last_partner,max_nn,"collide:nn_last_partner");
  max_nn_group = 1;
  memory->create(nn_last_partner_igroup,max_nn_group,"collide:nn_last_partner");
  memory->create(nn_last_partner_jgroup,max_nn_group,"collide:nn_last_partner");

  // initialize counters in case stats outputs them

  ncollide_one = nattempt_one = nreact_one = 0;
  ncollide_running = nattempt_running = nreact_running = 0;

  copymode = kokkos_flag = 0;
}

/* ---------------------------------------------------------------------- */

Collide::~Collide()
{
  if (copymode) return;

  delete [] style;
  delete [] mixID;
  delete random;

  memory->destroy(plist);
  memory->destroy(p2g);

  memory->destroy(subcell_id);
  memory->destroy(subcell_count);
  memory->destroy(subcell_first);
  memory->destroy(subcell_next);
  memory->destroy(subcell_ring);

  if (ngroups > 1) {
    delete [] ngroup;
    delete [] maxgroup;
    for (int i = 0; i < ngroups; i++) memory->destroy(glist[i]);
    delete [] glist;
    memory->destroy(gpair);
  }

  memory->destroy(dellist);
  memory->sfree(elist);
  memory->destroy(vremax);
  memory->destroy(vremax_initial);
  memory->destroy(remain);
  memory->destroy(species2group_last);
  memory->destroy(nn_last_partner);
  memory->destroy(nn_last_partner_igroup);
  memory->destroy(nn_last_partner_jgroup);

  memory->destroy(recomb_ijflag);
}

/* ---------------------------------------------------------------------- */

void Collide::init()
{
  // error check

  if (ambiflag && nearcp)
    error->all(FLERR,"Ambipolar collision model does not yet support "
               "near-neighbor collisions");

  if (ambiflag && subcellflag)
    error->all(FLERR,"Ambipolar collision model does not yet support "
               "subcell collisions");

  // the partners keyword cannot set both flags, this guards against
  //   a derived class or package setting them directly

  if (nearcp && subcellflag)
    error->all(FLERR,"Cannot use both nearcp and subcell collision partners");

  // require mixture to contain all species

  int imix = particle->find_mixture(mixID);
  if (imix < 0) error->all(FLERR,"Collision mixture does not exist");
  mixture = particle->mixture[imix];

  if (mixture->nspecies != particle->nspecies)
    error->all(FLERR,"Collision mixture does not contain all species");

  if (sparta->kokkos && !kokkos_flag)
    error->all(FLERR,"Must use Kokkos-supported collision style if "
               "Kokkos is enabled");

  // if rotstyle or vibstyle = DISCRETE,
  // check that extra rotation/vibration info is defined
  // for species that require it

  if (rotstyle == DISCRETE) {
    Particle::Species *species = particle->species;
    int nspecies = particle->nspecies;

    int flag = 0;
    for (int isp = 0; isp < nspecies; isp++) {
      if (species[isp].rotdof == 0) continue;
      if (species[isp].rotdof == 2 && species[isp].nrottemp != 1) flag++;
      if (species[isp].rotdof == 3 && species[isp].nrottemp != 3) flag++;
    }
    if (flag) {
      char str[128];
      snprintf(str,sizeof(str),"%d species do not define correct rotational "
              "temps for discrete model",flag);
      error->all(FLERR,str);
    }
  }

  if (vibstyle == DISCRETE) {
    index_vibmode = particle->find_custom((char *) "vibmode");

    Particle::Species *species = particle->species;
    int nspecies = particle->nspecies;

    int flag = 0;
    for (int isp = 0; isp < nspecies; isp++) {
      if (species[isp].vibdof <= 2) continue;
      if (index_vibmode < 0)
        error->all(FLERR,
                   "Fix vibmode must be used with discrete vibrational modes");
      if (species[isp].nvibmode != species[isp].vibdof / 2) flag++;
    }
    if (flag) {
      char str[128];
      snprintf(str,sizeof(str),"%d species do not define correct vibrational "
              "modes for discrete model",flag);
      error->all(FLERR,str);
    }
  }

  // reallocate one-cell data structs for one or many groups

  oldgroups = ngroups;
  ngroups = mixture->ngroup;

  if (ngroups != oldgroups) {
    if (oldgroups == 1) {
      memory->destroy(plist);
      npmax = 0;
      plist = NULL;
    }
    if (oldgroups > 1) {
      delete [] ngroup;
      delete [] maxgroup;
      for (int i = 0; i < oldgroups; i++) memory->destroy(glist[i]);
      delete [] glist;
      memory->destroy(gpair);
      ngroup = NULL;
      maxgroup = NULL;
      glist = NULL;
      gpair = NULL;
    }

    if (ngroups == 1) {
      memory->destroy(plist);
      memory->destroy(p2g);
      p2g = NULL;
      npmax = DELTAPART;
      memory->create(plist,npmax,"collide:plist");
    }
    if (ngroups > 1) {
      ngroup = new int[ngroups];
      maxgroup = new int[ngroups];
      glist = new int*[ngroups];
      for (int i = 0; i < ngroups; i++) {
        maxgroup[i] = DELTAPART;
        memory->create(glist[i],DELTAPART,"collide:glist");
      }
      memory->create(gpair,ngroups*ngroups,3,"collide:gpair");
    }
  }

  if (subcellflag && ngroups > 1)
    error->all(FLERR,"Cannot yet use subcell collisions with "
               "multiple collision groups");

  // (re)allocate subcell method data structs to match current plist length
  // also deallocates them if subcell method no longer enabled

  subcell_alloc();

  // allocate vremax,remain if group count changed
  // will always be allocated on first run since oldgroups = 0

  if (ngroups != oldgroups) {
    memory->destroy(vremax);
    memory->destroy(vremax_initial);
    memory->destroy(remain);
    nglocal = grid->nlocal;
    nglocalmax = nglocal;
    memory->create(vremax,nglocalmax,ngroups,ngroups,"collide:vremax");
    memory->create(vremax_initial,ngroups,ngroups,"collide:vremax_initial");
    if (remainflag)
      memory->create(remain,nglocalmax,ngroups,ngroups,"collide:remain");

    // vremax is uninitialized, so force it to be set on this run

    vre_first = 1;
  }

  // per-cell vremax and remain are per pair of groups, so also reset them
  //   on this run if the species to group assignment changed

  if (group_assignment_changed()) vre_first = 1;

  // set vremax_initial via values calculated by collide style
  // on every run, since they depend on the mixture's temperature and
  //   group assignments, which can change between runs

  for (int igroup = 0; igroup < ngroups; igroup++)
    for (int jgroup = 0; jgroup < ngroups; jgroup++)
      vremax_initial[igroup][jgroup] = vremax_init(igroup,jgroup);

  // allocate remain if remainflag was enabled after a previous run without it
  // remain is kept sized to nglocalmax whenever allocated, see grow_percell()
  // (if nglocalmax = 0, remain stays NULL and is grown later via remainflag)
  // also zero it if remainflag was off for the previous run, since
  //   pack/unpack/copy_grid_one() only migrate remain when remainflag is set

  if (remainflag && (!remain || !remainflag_last)) {
    if (!remain)
      memory->create(remain,nglocalmax,ngroups,ngroups,"collide:remain");
    for (int icell = 0; icell < nglocalmax; icell++)
      for (int igroup = 0; igroup < ngroups; igroup++)
        for (int jgroup = 0; jgroup < ngroups; jgroup++)
          remain[icell][igroup][jgroup] = 0.0;
  }
  remainflag_last = remainflag;

  // if recombination reactions exist, set flags per species pair

  recombflag = 0;
  if (react) {
    recombflag = react->recombflag;
    recomb_boost_inverse = react->recomb_boost_inverse;
  }

  if (recombflag) {
    int nspecies = particle->nspecies;
    memory->destroy(recomb_ijflag);
    memory->create(recomb_ijflag,nspecies,nspecies,"collide:recomb_ijflag");
    for (int i = 0; i < nspecies; i++)
      for (int j = 0; j < nspecies; j++)
        recomb_ijflag[i][j] = react->recomb_exist(i,j);
  }

  // find ambipolar fix
  // set ambipolar vector/array indices
  // if reactions defined, check that they are valid ambipolar reactions

  if (ambiflag) {
    index_ionambi = particle->find_custom((char *) "ionambi");
    index_velambi = particle->find_custom((char *) "velambi");
    if (index_ionambi < 0 || index_velambi < 0)
      error->all(FLERR,"Collision ambipolar without fix ambipolar");

    // custom attributes can exist without the fix, e.g. from a restart file

    int ifix;
    for (ifix = 0; ifix < modify->nfix; ifix++)
      if (strcmp(modify->fix[ifix]->style,"ambipolar") == 0 ||
          strcmp(modify->fix[ifix]->style,"ambipolar/kk") == 0) break;
    if (ifix == modify->nfix)
      error->all(FLERR,"Collision ambipolar without fix ambipolar");
    if (react) react->ambi_check();

    FixAmbipolar *afix = (FixAmbipolar *) modify->fix[ifix];
    ambispecies = afix->especies;
    ions = afix->ions;
  }

  // if ambipolar and multiple groups in mixture, ambispecies must be its own group

  if (ambiflag && mixture->ngroup > 1) {
    int *species2group = mixture->species2group;
    int egroup = species2group[ambispecies];
    if (mixture->groupsize[egroup] != 1)
      error->all(FLERR,"Multigroup ambipolar collisions require "
                 "electrons be their own group");
  }

  // warn if ambipolar and a single group (e.g. collide ... all)
  // the light electrons inflate the single-group vremax, so many more
  //   collision attempts are made than with a per-species grouping
  // grouping electrons separately (e.g. collide ... species) is far faster

  if (ambiflag && mixture->ngroup == 1)
    error->warning(FLERR,"Single-group ambipolar collisions are inefficient; "
                   "grouping electrons separately (e.g. collide ... species) "
                   "is recommended");

  // vre_next = next timestep to zero vremax & remain, based on vre_every

  if (vre_every) vre_next = (update->ntimestep/vre_every)*vre_every + vre_every;
  else vre_next = update->laststep + 1;

  // if requested reset vremax & remain
  // must be after per-species vremax_initial is setup

  if (vre_first || vre_start) {
    reset_vremax();
    vre_first = 0;
  }

  // initialize running stats before each run

  ncollide_running = nattempt_running = nreact_running = 0;
}

/* ----------------------------------------------------------------------
   return 1 if mixture->species2group differs from the previous call,
     else 0, and store the current assignment for the next call
   always 1 on the first call
------------------------------------------------------------------------- */

int Collide::group_assignment_changed()
{
  int nspecies = particle->nspecies;
  int *species2group = mixture->species2group;

  int changed = 0;
  if (nspecies != nspecies_last || !species2group_last) changed = 1;
  else {
    for (int isp = 0; isp < nspecies; isp++)
      if (species2group[isp] != species2group_last[isp]) changed = 1;
  }

  if (nspecies != nspecies_last) {
    memory->destroy(species2group_last);
    memory->create(species2group_last,nspecies,"collide:species2group_last");
    nspecies_last = nspecies;
  }
  for (int isp = 0; isp < nspecies; isp++)
    species2group_last[isp] = species2group[isp];

  return changed;
}

/* ---------------------------------------------------------------------- */

void Collide::setup()
{
  // copy Update list of gas/gas collision computes
  // done once after Update->setup()

  glist_active = update->glist_active;
}

/* ----------------------------------------------------------------------
   NTC algorithm
------------------------------------------------------------------------- */

void Collide::collisions()
{
  // if requested, reset vrwmax & remain

  if (update->ntimestep == vre_next) {
    reset_vremax();
    vre_next += vre_every;
  }

  // copy Update count of gas/gas collision computes active on this timestep

  ngas_tally = update->ngas_tally;

  // counters

  ncollide_one = nattempt_one = nreact_one = 0;
  ndelete = 0;

  // perform collisions:
  // variant for ambipolar approximation or not
  // variant for subcell flag or not (subcell requires a single group)
  // variant for nearcp flag or not
  // variant for ngas_tally active or not
  // variant for single group or multiple groups

  if (!ambiflag) {
    if (subcellflag) {
      int dimension = domain->dimension;
      if (!ngas_tally) {
        if (dimension == 2) collisions_one_subcell<2,0>();
        else collisions_one_subcell<3,0>();
      } else {
        if (dimension == 2) collisions_one_subcell<2,1>();
        else collisions_one_subcell<3,1>();
      }
    } else if (!nearcp) {
      if (!ngas_tally) {
        if (ngroups == 1) collisions_one<0,0>();
        else collisions_group<0,0>();
      } else if (ngas_tally) {
        if (ngroups == 1) collisions_one<0,1>();
        else collisions_group<0,1>();
      }
    } else if (nearcp) {
      if (!ngas_tally) {
        if (ngroups == 1) collisions_one<1,0>();
        else collisions_group<1,0>();
      } else if (ngas_tally) {
        if (ngroups == 1) collisions_one<1,1>();
        else collisions_group<1,1>();
      }
    }
  } else if (ambiflag) {
    if (!ngas_tally) {
      if (ngroups == 1) collisions_one_ambipolar<0>();
      else collisions_group_ambipolar<0>();
    } else if (ngas_tally) {
      if (ngroups == 1) collisions_one_ambipolar<1>();
      else collisions_group_ambipolar<1>();
    }
  }

  // remove any particles deleted in chemistry reactions
  // if reactions occurred, particles are no longer sorted
  // e.g. compress_reactions may have reallocated particle->next vector

  if (ndelete) particle->compress_reactions(ndelete,dellist);
  if (react) particle->sorted = 0;

  // accumulate running totals

  nattempt_running += nattempt_one;
  ncollide_running += ncollide_one;
  nreact_running += nreact_one;
}

/* ----------------------------------------------------------------------
   NTC algorithm for a single group
------------------------------------------------------------------------- */

template < int NEARCP, int GASTALLY > void Collide::collisions_one()
{
  int i,j,k,m,n,ip,np;
  int nattempt,reactflag;
  double attempt,volume;
  Particle::OnePart iorig,jorig;
  Particle::OnePart *ipart,*jpart,*kpart;

  // loop over cells I own

  Grid::ChildInfo *cinfo = grid->cinfo;

  Particle::OnePart *particles = particle->particles;
  int *next = particle->next;

  for (int icell = 0; icell < nglocal; icell++) {
    np = cinfo[icell].count;
    if (np <= 1) continue;

    if (NEARCP) {
      if (np > max_nn) realloc_nn(np,nn_last_partner);
      memset(nn_last_partner,0,np*sizeof(int));
    }

    ip = cinfo[icell].first;
    volume = cinfo[icell].volume / cinfo[icell].weight;
    if (volume == 0.0) error->one(FLERR,"Collision cell volume is zero");

    // setup particle list for this cell

    if (np > npmax) {
      while (np > npmax) npmax += DELTAPART;
      memory->destroy(plist);
      memory->create(plist,npmax,"collide:plist");
    }

    n = 0;
    while (ip >= 0) {
      plist[n++] = ip;
      ip = next[ip];
    }

    // attempt = exact collision attempt count for all particles in cell
    // nattempt = rounded attempt with RN
    // if no attempts, continue to next grid cell

    attempt = attempt_collision(icell,np,volume);
    nattempt = static_cast<int> (attempt);

    if (!nattempt) continue;
    nattempt_one += nattempt;

    // perform collisions
    // select random pair of particles, cannot be same
    // test if collision actually occurs

    for (int iattempt = 0; iattempt < nattempt; iattempt++) {
      i = np * random->uniform();
      if (NEARCP) {
        j = find_nn(i,np);
        if (j < 0) continue;
      } else {
        j = np * random->uniform();
        while (i == j) j = np * random->uniform();
      }

      ipart = &particles[plist[i]];
      jpart = &particles[plist[j]];

      // test if collision actually occurs
      // continue to next collision if no reaction

      if (!test_collision(icell,0,0,ipart,jpart)) continue;

      if (NEARCP) nn_pair(nn_last_partner,nn_last_partner,i,j);

      // if recombination reaction is possible for this IJ pair
      // pick a 3rd particle to participate and set cell number density
      // unless boost factor turns it off, or there is no 3rd particle

      if (recombflag && recomb_ijflag[ipart->ispecies][jpart->ispecies]) {
        if (random->uniform() > react->recomb_boost_inverse)
          react->recomb_species = -1;
        else if (np <= 2)
          react->recomb_species = -1;
        else {
          k = np * random->uniform();
          while (k == i || k == j) k = np * random->uniform();
          react->recomb_part3 = &particles[plist[k]];
          react->recomb_species = react->recomb_part3->ispecies;
          react->recomb_density = np * update->fnum / volume;
        }
      }

      // perform collision and possible reaction
      // if GASTALLY: tally prep with iorig/jorig, then trigger tally

      if (GASTALLY) {
        memcpy(&iorig,ipart,sizeof(Particle::OnePart));
        memcpy(&jorig,jpart,sizeof(Particle::OnePart));
      }

      setup_collision(ipart,jpart);
      reactflag = perform_collision(ipart,jpart,kpart);
      ncollide_one++;

      if (GASTALLY)
        for (m = 0; m < ngas_tally; m++)
          glist_active[m]->gas_tally(icell,reactflag,
                                     &iorig,&jorig,ipart,jpart,kpart);

      if (reactflag) nreact_one++;
      else continue;

      // if jpart destroyed: delete from plist, add particle to deletion list
      // exit attempt loop if only single particle left

      if (!jpart) {
        if (ndelete == maxdelete) {
          maxdelete += DELTADELETE;
          memory->grow(dellist,maxdelete,"collide:dellist");
        }
        dellist[ndelete++] = plist[j];
        np--;
        plist[j] = plist[np];
        if (NEARCP) nn_move(nn_last_partner,nn_last_partner,j,np);
        if (np < 2) break;
      }

      // if kpart created, add to plist
      // kpart was just added to particle list, so index = nlocal-1
      // particle data structs may have been realloced by kpart

      if (kpart) {
        if (np == npmax) {
          npmax += DELTAPART;
          memory->grow(plist,npmax,"collide:plist");
        }
        if (NEARCP) set_nn(np);
        plist[np++] = particle->nlocal-1;
        particles = particle->particles;
      }
    }
  }
}

/* ----------------------------------------------------------------------
   NTC algorithm for a single group with transient adaptive subcells
   Bird's alternative to nearest-neighbor collision partner selection:
     each timestep, bin particles in cell into a transient grid of
     subcells with (on average) one or more particles per subcell,
     select collision partner from same subcell if possible,
     else from expanding shells of neighbor subcells
   keeps mean collision separation small even for large cells,
     see Bird 2007 (Sophisticated DSMC) and
     Gallis et al, Phys Fluids 21, 017103 (2009)
------------------------------------------------------------------------- */

template < int DIM, int GASTALLY > void Collide::collisions_one_subcell()
{
  int i,j,k,m,n,ip,np;
  int nattempt,reactflag;
  double attempt,volume;
  Particle::OnePart iorig,jorig;
  Particle::OnePart *ipart,*jpart,*kpart;

  int nsub,nsubsq,isc,jsc,scount,jexcl,nclone,jc;
  double *xi = NULL;
  int ibox,jbox,kbox,radius,nring,ncand,jcand;
  int ilo,ihi,jlo,jhi,klo,khi,i2,j2,k2;
  double lo[3],ood[3];

  // loop over cells I own

  Grid::ChildInfo *cinfo = grid->cinfo;
  Grid::ChildCell *cells = grid->cells;

  Particle::OnePart *particles = particle->particles;
  int *next = particle->next;

  for (int icell = 0; icell < nglocal; icell++) {
    np = cinfo[icell].count;
    if (np <= 1) continue;

    ip = cinfo[icell].first;
    volume = cinfo[icell].volume / cinfo[icell].weight;
    if (volume == 0.0) error->one(FLERR,"Collision cell volume is zero");

    // setup particle list and subcell vectors for this cell

    if (np > npmax) {
      while (np > npmax) npmax += DELTAPART;
      memory->destroy(plist);
      memory->create(plist,npmax,"collide:plist");
      subcell_alloc();
    }

    // nn_last_partner[i] = index+1 of last collision partner of particle I
    // used to avoid an immediate 2nd collision of the same pair, as in
    //   Bird's nearest-neighbor scheme and the nearcp option
    // repeat collisions of a pair are statistically equivalent to a single
    //   collision, so they lower the effective collision rate and inflate
    //   transport coefficients
    // with ~1 particle per subcell the partner is drawn from a small stable
    //   neighborhood, so repeats are common (measured 7% of collisions) and
    //   excluding them matters: for Fourier heat flow, omitting this test
    //   raised the thermal conductivity 7.4% above the random-selection
    //   value, while with the test it agrees to within 1%

    if (np > max_nn) realloc_nn(np,nn_last_partner);
    memset(nn_last_partner,0,np*sizeof(int));

    n = 0;
    while (ip >= 0) {
      plist[n++] = ip;
      ip = next[ip];
    }

    // attempt = exact collision attempt count for all particles in cell
    // nattempt = rounded attempt with RN

    attempt = attempt_collision(icell,np,volume);
    nattempt = static_cast<int> (attempt);

    if (!nattempt) continue;
    nattempt_one += nattempt;

    // bin particles in cell into transient grid of subcells
    // nsub = # of subcells in each dimension = floor(np^(1/DIM))
    //   so that # of subcells <= np, one or more particles per subcell
    //   small tolerance insures exact roots are not rounded down

    if (DIM == 2) nsub = static_cast<int> (sqrt((double) np) + 1.0e-9);
    else nsub = static_cast<int> (cbrt((double) np) + 1.0e-9);
    nsubsq = nsub*nsub;

    lo[0] = cells[icell].lo[0];
    lo[1] = cells[icell].lo[1];
    lo[2] = cells[icell].lo[2];
    ood[0] = nsub / (cells[icell].hi[0] - lo[0]);
    ood[1] = nsub / (cells[icell].hi[1] - lo[1]);
    if (DIM == 3) ood[2] = nsub / (cells[icell].hi[2] - lo[2]);
    else ood[2] = 0.0;

    subcell_rebin(DIM,np,nsub,lo,ood);

    // perform collisions
    // select random first particle
    // select collision partner from same or nearby subcell, cannot be same
    // test if collision actually occurs

    for (int iattempt = 0; iattempt < nattempt; iattempt++) {
      i = np * random->uniform();
      isc = subcell_id[i];
      jexcl = -1;
      j = -1;

      // clones of particle I, i.e. particles at zero distance created by
      //   cell weighting, have the same velocity as I so cannot collide
      //   with it, and are always in the same subcell as I
      // nclone = # of clones of I, usually 0
      // the attempt count includes clone pairs, so as with random partner
      //   selection a clone pair must use up an attempt: reject the attempt
      //   with probability nclone/(np-1), the chance that a uniformly
      //   random partner is a clone of I, else select a partner that is
      //   not a clone of I
      // no random number is drawn when I has no clones

      scount = subcell_count[isc];
      nclone = 0;
      if (scount >= 2) {
        xi = particles[plist[i]].x;
        for (jc = subcell_first[isc]; jc >= 0; jc = subcell_next[jc])
          if (jc != i && zero_distance(xi,particles[plist[jc]].x)) nclone++;
      }
      if (nclone && random->uniform()*(np-1) < nclone) continue;

      // if another particle is in same subcell, select partner randomly
      //   from the others in the same subcell, excluding clones of I
      // if partner was just collided with by particle I and
      //   others are in same subcell, select a different partner,
      //   else fall thru to shell search for next-nearest partner

      if (scount-nclone >= 2) {
        do {
          jcand = static_cast<int> (scount*random->uniform());
          j = subcell_first[isc];
          while (jcand--) j = subcell_next[j];
        } while (j == i || (nclone && zero_distance(xi,particles[plist[j]].x)));

        if (nn_last_partner[i] == j+1 && nn_last_partner[j] == i+1) {
          jexcl = j;
          if (scount-nclone > 2) {
            do {
              jcand = static_cast<int> (scount*random->uniform());
              j = subcell_first[isc];
              while (jcand--) j = subcell_next[j];
            } while (j == i || j == jexcl ||
                     (nclone && zero_distance(xi,particles[plist[j]].x)));
          } else j = -1;
        }
      }

      // search shells of neighbor subcells with increasing radius
      //   until one or more candidate partners found
      // select partner randomly from all particles in the shell
      // shell list of subcells is clipped to bounds of subcell grid

      if (j < 0) {
        ibox = isc % nsub;
        jbox = (isc / nsub) % nsub;
        kbox = isc / nsubsq;      // 0 for DIM = 2

        for (radius = 1; radius < nsub; radius++) {
          nring = 0;
          ilo = MAX(ibox-radius,0);
          ihi = MIN(ibox+radius,nsub-1);
          jlo = MAX(jbox-radius+1,0);
          jhi = MIN(jbox+radius-1,nsub-1);

          if (DIM == 2) {

            // bottom/top rows of shell, full extent in x
            // left/right columns of shell, exclusive extent in y

            if (jbox-radius >= 0)
              for (i2 = ilo; i2 <= ihi; i2++)
                subcell_ring[nring++] = (jbox-radius)*nsub + i2;
            if (jbox+radius < nsub)
              for (i2 = ilo; i2 <= ihi; i2++)
                subcell_ring[nring++] = (jbox+radius)*nsub + i2;
            if (ibox-radius >= 0)
              for (j2 = jlo; j2 <= jhi; j2++)
                subcell_ring[nring++] = j2*nsub + (ibox-radius);
            if (ibox+radius < nsub)
              for (j2 = jlo; j2 <= jhi; j2++)
                subcell_ring[nring++] = j2*nsub + (ibox+radius);

          } else {

            // bottom/top faces of shell, full extent in x,y
            // front/back faces of shell, full extent in x, exclusive in z
            // left/right faces of shell, exclusive extent in y,z

            int jflo = MAX(jbox-radius,0);
            int jfhi = MIN(jbox+radius,nsub-1);
            klo = MAX(kbox-radius+1,0);
            khi = MIN(kbox+radius-1,nsub-1);

            if (kbox-radius >= 0)
              for (j2 = jflo; j2 <= jfhi; j2++)
                for (i2 = ilo; i2 <= ihi; i2++)
                  subcell_ring[nring++] = (kbox-radius)*nsubsq + j2*nsub + i2;
            if (kbox+radius < nsub)
              for (j2 = jflo; j2 <= jfhi; j2++)
                for (i2 = ilo; i2 <= ihi; i2++)
                  subcell_ring[nring++] = (kbox+radius)*nsubsq + j2*nsub + i2;
            if (jbox-radius >= 0)
              for (k2 = klo; k2 <= khi; k2++)
                for (i2 = ilo; i2 <= ihi; i2++)
                  subcell_ring[nring++] = k2*nsubsq + (jbox-radius)*nsub + i2;
            if (jbox+radius < nsub)
              for (k2 = klo; k2 <= khi; k2++)
                for (i2 = ilo; i2 <= ihi; i2++)
                  subcell_ring[nring++] = k2*nsubsq + (jbox+radius)*nsub + i2;
            if (ibox-radius >= 0)
              for (k2 = klo; k2 <= khi; k2++)
                for (j2 = jlo; j2 <= jhi; j2++)
                  subcell_ring[nring++] = k2*nsubsq + j2*nsub + (ibox-radius);
            if (ibox+radius < nsub)
              for (k2 = klo; k2 <= khi; k2++)
                for (j2 = jlo; j2 <= jhi; j2++)
                  subcell_ring[nring++] = k2*nsubsq + j2*nsub + (ibox+radius);
          }

          // ncand = # of candidate partners in shell subcells
          // if none, expand search to next shell

          ncand = 0;
          for (m = 0; m < nring; m++) ncand += subcell_count[subcell_ring[m]];
          if (!ncand) continue;

          // select random particle from all candidates in shell

          jcand = static_cast<int> (ncand*random->uniform());
          jsc = subcell_ring[0];
          for (m = 0; m < nring; m++) {
            jsc = subcell_ring[m];
            if (jcand < subcell_count[jsc]) break;
            jcand -= subcell_count[jsc];
          }
          j = subcell_first[jsc];
          while (jcand--) j = subcell_next[j];

          // if partner was just collided with by particle I:
          // select a different partner from shell if it has others,
          //   else expand search to next shell for next-nearest partner

          if (nn_last_partner[i] == j+1 && nn_last_partner[j] == i+1) {
            jexcl = j;
            if (ncand > 1) {
              do {
                jcand = static_cast<int> (ncand*random->uniform());
                for (m = 0; m < nring; m++) {
                  jsc = subcell_ring[m];
                  if (jcand < subcell_count[jsc]) break;
                  jcand -= subcell_count[jsc];
                }
                j = subcell_first[jsc];
                while (jcand--) j = subcell_next[j];
              } while (j == jexcl);
            } else {
              j = -1;
              continue;
            }
          }
          break;
        }

        // only remaining partner is the one just collided with: accept it
        // if there is none, all other particles in the cell are clones of I

        if (j < 0) j = jexcl;
        if (j < 0) continue;
      }

      ipart = &particles[plist[i]];
      jpart = &particles[plist[j]];

      // test if collision actually occurs
      // continue to next collision if no reaction

      if (!test_collision(icell,0,0,ipart,jpart)) continue;

      nn_pair(nn_last_partner,nn_last_partner,i,j);

      // if recombination reaction is possible for this IJ pair
      // pick a 3rd particle to participate and set cell number density
      // unless boost factor turns it off, or there is no 3rd particle

      if (recombflag && recomb_ijflag[ipart->ispecies][jpart->ispecies]) {
        if (random->uniform() > react->recomb_boost_inverse)
          react->recomb_species = -1;
        else if (np <= 2)
          react->recomb_species = -1;
        else {
          k = np * random->uniform();
          while (k == i || k == j) k = np * random->uniform();
          react->recomb_part3 = &particles[plist[k]];
          react->recomb_species = react->recomb_part3->ispecies;
          react->recomb_density = np * update->fnum / volume;
        }
      }

      // perform collision and possible reaction
      // if GASTALLY: tally prep with iorig/jorig, then trigger tally

      if (GASTALLY) {
        memcpy(&iorig,ipart,sizeof(Particle::OnePart));
        memcpy(&jorig,jpart,sizeof(Particle::OnePart));
      }

      setup_collision(ipart,jpart);
      reactflag = perform_collision(ipart,jpart,kpart);
      ncollide_one++;

      if (GASTALLY)
        for (m = 0; m < ngas_tally; m++)
          glist_active[m]->gas_tally(icell,reactflag,
                                     &iorig,&jorig,ipart,jpart,kpart);

      if (reactflag) nreact_one++;
      else continue;

      // if jpart destroyed: delete from plist, add particle to deletion list
      // exit attempt loop if only single particle left

      if (!jpart) {
        if (ndelete == maxdelete) {
          maxdelete += DELTADELETE;
          memory->grow(dellist,maxdelete,"collide:dellist");
        }
        dellist[ndelete++] = plist[j];
        np--;
        plist[j] = plist[np];
        nn_move(nn_last_partner,nn_last_partner,j,np);
        subcell_unbin_one(j,np);
        if (np < 2) break;
      }

      // if kpart created, add to plist
      // kpart was just added to particle list, so index = nlocal-1
      // particle data structs may have been realloced by kpart

      int subcell_regrow = 0;
      if (kpart) {
        if (np == npmax) {
          npmax += DELTAPART;
          memory->grow(plist,npmax,"collide:plist");
          subcell_alloc();
          subcell_regrow = 1;
        }
        set_nn(np);
        plist[np++] = particle->nlocal-1;
        particles = particle->particles;
      }

      // if plist was changed by a reaction,
      // keep the subcell vectors consistent with plist
      // keep same subcell grid even though np has changed by one
      // a deleted particle was already unbound above by subcell_unbin_one()
      // a created particle is appended at the end of plist and moves no
      //   other particle, so it can be binned by itself in O(1)
      // subcell_alloc() above discards the vectors, so only a grow still
      //   requires a full rebin

      if (subcell_regrow) subcell_rebin(DIM,np,nsub,lo,ood);
      else if (kpart) subcell_bin_one(DIM,np-1,nsub,lo,ood);
    }
  }
}

/* ----------------------------------------------------------------------
   allocate/reallocate subcell method vectors to length npmax
   contents do not persist, vectors are refilled for each grid cell
   deallocate and skip if subcell method not enabled
------------------------------------------------------------------------- */

void Collide::subcell_alloc()
{
  memory->destroy(subcell_id);
  memory->destroy(subcell_count);
  memory->destroy(subcell_first);
  memory->destroy(subcell_next);
  memory->destroy(subcell_ring);
  subcell_id = subcell_count = subcell_first = subcell_next =
    subcell_ring = NULL;

  if (!subcellflag || ngroups > 1) return;

  memory->create(subcell_id,npmax,"collide:subcell_id");
  memory->create(subcell_count,npmax,"collide:subcell_count");
  memory->create(subcell_first,npmax,"collide:subcell_first");
  memory->create(subcell_next,npmax,"collide:subcell_next");
  memory->create(subcell_ring,npmax,"collide:subcell_ring");
}

/* ----------------------------------------------------------------------
   bin np particles in plist into transient grid of subcells
   nsub = # of subcells in each dimension of grid cell
   lo = lower corner of grid cell, ood = inverse subcell edge lengths
   creates subcell_first/next linked list of particles in each subcell
   subcell indices are clamped to grid bounds
     to guard against round-off for particles on upper cell faces
------------------------------------------------------------------------- */

void Collide::subcell_rebin(int dim, int np, int nsub, double *lo, double *ood)
{
  int ix,iy,iz,isc;
  double *x;

  int nsubcell = nsub*nsub;
  if (dim == 3) nsubcell *= nsub;

  for (isc = 0; isc < nsubcell; isc++) {
    subcell_count[isc] = 0;
    subcell_first[isc] = -1;
  }

  Particle::OnePart *particles = particle->particles;

  for (int n = 0; n < np; n++) {
    x = particles[plist[n]].x;
    ix = static_cast<int> ((x[0]-lo[0])*ood[0]);
    ix = MIN(MAX(ix,0),nsub-1);
    iy = static_cast<int> ((x[1]-lo[1])*ood[1]);
    iy = MIN(MAX(iy,0),nsub-1);
    if (dim == 3) {
      iz = static_cast<int> ((x[2]-lo[2])*ood[2]);
      iz = MIN(MAX(iz,0),nsub-1);
    } else iz = 0;

    isc = (iz*nsub + iy)*nsub + ix;
    subcell_id[n] = isc;
    subcell_next[n] = subcell_first[isc];
    subcell_first[isc] = n;
    subcell_count[isc]++;
  }
}

/* ----------------------------------------------------------------------
   bin a single particle at index n of plist into its subcell
   used when a reaction appends one particle to the end of plist,
     which leaves the subcell index of every other particle unchanged
   binning arithmetic is identical to subcell_rebin()
   n is the largest plist index, and subcell_rebin() chains particles in
     order of decreasing index, so pushing n onto the front of its chain
     leaves the same chain ordering a full rebin would produce
------------------------------------------------------------------------- */

void Collide::subcell_bin_one(int dim, int n, int nsub, double *lo, double *ood)
{
  int ix,iy,iz,isc;
  double *x;

  x = particle->particles[plist[n]].x;
  ix = static_cast<int> ((x[0]-lo[0])*ood[0]);
  ix = MIN(MAX(ix,0),nsub-1);
  iy = static_cast<int> ((x[1]-lo[1])*ood[1]);
  iy = MIN(MAX(iy,0),nsub-1);
  if (dim == 3) {
    iz = static_cast<int> ((x[2]-lo[2])*ood[2]);
    iz = MIN(MAX(iz,0),nsub-1);
  } else iz = 0;

  isc = (iz*nsub + iy)*nsub + ix;
  subcell_id[n] = isc;
  subcell_next[n] = subcell_first[isc];
  subcell_first[isc] = n;
  subcell_count[isc]++;
}

/* ----------------------------------------------------------------------
   remove plist index j from the subcell chains after a reaction deleted it
   the caller has already done np-- and plist[j] = plist[np], so the
     particle formerly at index np now lives at index j
   subcell_rebin() leaves every chain ordered by decreasing plist index,
     so j is reinserted at its sorted position to preserve that ordering,
     which makes this produce exactly the chains a full rebin would
   chains hold ~1 particle on average, so both walks are O(1) in practice
------------------------------------------------------------------------- */

void Collide::subcell_unbin_one(int j, int np)
{
  int isc,jsc,prev,k;

  // unlink j from its own chain

  isc = subcell_id[j];
  prev = -1;
  k = subcell_first[isc];
  while (k != j) {
    prev = k;
    k = subcell_next[k];
  }
  if (prev < 0) subcell_first[isc] = subcell_next[j];
  else subcell_next[prev] = subcell_next[j];
  subcell_count[isc]--;

  // if j was the last particle there is nothing to relabel

  if (np == j) return;

  // unlink old index np from its chain, then relink it under its new
  //   index j at the position that keeps the chain in decreasing order
  // count of that chain is unchanged, one index replaces another

  jsc = subcell_id[np];
  prev = -1;
  k = subcell_first[jsc];
  while (k != np) {
    prev = k;
    k = subcell_next[k];
  }
  if (prev < 0) subcell_first[jsc] = subcell_next[np];
  else subcell_next[prev] = subcell_next[np];

  prev = -1;
  k = subcell_first[jsc];
  while (k >= 0 && k > j) {
    prev = k;
    k = subcell_next[k];
  }
  subcell_next[j] = k;
  if (prev < 0) subcell_first[jsc] = j;
  else subcell_next[prev] = j;
  subcell_id[j] = jsc;
}

/* ----------------------------------------------------------------------
   NTC algorithm for multiple groups, loop over pairs of groups
   pre-compute # of attempts per group pair
------------------------------------------------------------------------- */

template < int NEARCP, int GASTALLY > void Collide::collisions_group()
{
  int i,j,k,m,n,ii,jj,ip,np,isp,ng;
  int pindex,ipair,igroup,jgroup,newgroup,ngmax;
  int nattempt,reactflag;
  int *ni,*nj,*ilist,*jlist;
  int *nn_igroup,*nn_jgroup;
  double attempt,volume;
  Particle::OnePart iorig,jorig;
  Particle::OnePart *ipart,*jpart,*kpart;

  // loop over cells I own

  Grid::ChildInfo *cinfo = grid->cinfo;

  Particle::OnePart *particles = particle->particles;
  int *next = particle->next;
  int *species2group = mixture->species2group;

  for (int icell = 0; icell < nglocal; icell++) {
    np = cinfo[icell].count;
    if (np <= 1) continue;

    ip = cinfo[icell].first;
    volume = cinfo[icell].volume / cinfo[icell].weight;
    if (volume == 0.0) error->one(FLERR,"Collision cell volume is zero");

    // reallocate plist and p2g if necessary

    if (np > npmax) {
      while (np > npmax) npmax += DELTAPART;
      memory->destroy(plist);
      memory->create(plist,npmax,"collide:plist");
      memory->destroy(p2g);
      memory->create(p2g,npmax,2,"collide:p2g");
    }

    // plist = particle list for entire cell
    // glist[igroup][i] = index in plist of Ith particle in Igroup
    // ngroup[igroup] = particle count in Igroup
    // p2g[i][0] = Igroup for Ith particle in plist
    // p2g[i][1] = index within glist[igroup] of Ith particle in plist

    for (i = 0; i < ngroups; i++) ngroup[i] = 0;
    n = 0;

    while (ip >= 0) {
      isp = particles[ip].ispecies;
      igroup = species2group[isp];
      if (ngroup[igroup] == maxgroup[igroup]) {
        maxgroup[igroup] += DELTAPART;
        memory->grow(glist[igroup],maxgroup[igroup],"collide:glist");
      }
      ng = ngroup[igroup];
      glist[igroup][ng] = n;
      p2g[n][0] = igroup;
      p2g[n][1] = ng;
      plist[n] = ip;
      ngroup[igroup]++;
      n++;
      ip = next[ip];
    }

    if (NEARCP) {
      ngmax = 0;
      for (i = 0; i < ngroups; i++) ngmax = MAX(ngmax,ngroup[i]);
      set_nn_group(ngmax);
    }

    // attempt = exact collision attempt count for a pair of groups
    // double loop over N^2 / 2 pairs of groups
    // nattempt = rounded attempt with RN
    // NOTE: not using RN for rounding of nattempt
    // gpair = list of group pairs when nattempt > 0

    npair = 0;
    for (igroup = 0; igroup < ngroups; igroup++)
      for (jgroup = igroup; jgroup < ngroups; jgroup++) {
        attempt = attempt_collision(icell,igroup,jgroup,volume);
        nattempt = static_cast<int> (attempt);

        if (nattempt) {
          gpair[npair][0] = igroup;
          gpair[npair][1] = jgroup;
          gpair[npair][2] = nattempt;
          nattempt_one += nattempt;
          npair++;
        }
      }

    // perform collisions for each pair of groups in gpair list
    // select random particle in each group
    // if igroup = jgroup, cannot be same particle
    // test if collision actually occurs
    // if chemistry occurs, move output I,J,K particles to new group lists
    // if chemistry occurs, exit attempt loop if group counts become too small
    // Ni and Nj are pointers to value in ngroup vector
    //   b/c need to stay current as chemistry occurs
    // NOTE: OK to use pre-computed nattempt when Ngroup may have changed via react?

    for (ipair = 0; ipair < npair; ipair++) {
      igroup = gpair[ipair][0];
      jgroup = gpair[ipair][1];
      nattempt = gpair[ipair][2];

      ni = &ngroup[igroup];
      nj = &ngroup[jgroup];
      ilist = glist[igroup];
      jlist = glist[jgroup];

      // re-test for no possible attempts
      // could have changed due to reactions in previous group pairs

      if (*ni == 0 || *nj == 0) continue;
      if (igroup == jgroup && *ni == 1) continue;

      // group counts may have grown via reactions in previous group pairs

      if (NEARCP) {
        set_nn_group(MAX(*ni,*nj));
        nn_igroup = nn_last_partner_igroup;
        if (igroup == jgroup) nn_jgroup = nn_last_partner_igroup;
        else nn_jgroup = nn_last_partner_jgroup;
        memset(nn_igroup,0,(*ni)*sizeof(int));
        if (igroup != jgroup) memset(nn_jgroup,0,(*nj)*sizeof(int));
      }

      for (int iattempt = 0; iattempt < nattempt; iattempt++) {
        i = *ni * random->uniform();
        if (NEARCP) {
          j = find_nn_group(i,ilist,*nj,jlist,plist,nn_igroup,nn_jgroup);
          if (j < 0) continue;
        } else {
          j = *nj * random->uniform();
          if (igroup == jgroup)
            while (i == j) j = *nj * random->uniform();
        }

        ipart = &particles[plist[ilist[i]]];
        jpart = &particles[plist[jlist[j]]];

        // test if collision actually occurs
        // continue to next collision if no reaction

        if (!test_collision(icell,igroup,jgroup,ipart,jpart)) continue;

        if (NEARCP) nn_pair(nn_igroup,nn_jgroup,i,j);

        // if recombination reaction is possible for this IJ pair
        // pick a 3rd particle to participate and set cell number density
        // unless boost factor turns it off, or there is no 3rd particle

        if (recombflag && recomb_ijflag[ipart->ispecies][jpart->ispecies]) {
          if (random->uniform() > react->recomb_boost_inverse)
            react->recomb_species = -1;
          else if (np <= 2)
            react->recomb_species = -1;
          else {
            ii = ilist[i];
            jj = jlist[j];
            k = np * random->uniform();
            while (k == ii || k == jj) k = np * random->uniform();
            react->recomb_part3 = &particles[plist[k]];
            react->recomb_species = react->recomb_part3->ispecies;
            react->recomb_density = np * update->fnum / volume;
          }
        }

        // perform collision and possible reaction
        // if GASTALLY: tally prep with iorig/jorig, then trigger tally

        if (GASTALLY) {
          memcpy(&iorig,ipart,sizeof(Particle::OnePart));
          memcpy(&jorig,jpart,sizeof(Particle::OnePart));
        }

        setup_collision(ipart,jpart);
        reactflag = perform_collision(ipart,jpart,kpart);
        ncollide_one++;

        if (GASTALLY)
          for (m = 0; m < ngas_tally; m++)
            glist_active[m]->gas_tally(icell,reactflag,
                                       &iorig,&jorig,ipart,jpart,kpart);

        if (reactflag) nreact_one++;
        else continue;

        // ipart may now be in different group
        // reset ilist,jlist after addgroup() in case it realloced glist

        newgroup = species2group[ipart->ispecies];
        if (newgroup != igroup) {
          addgroup(newgroup,ilist[i]);
          if (NEARCP && newgroup == jgroup) {
            set_nn_group(*nj-1);
            nn_igroup = nn_last_partner_igroup;
            nn_jgroup = nn_last_partner_jgroup;
            nn_jgroup[*nj-1] = 0;
          }
          delgroup(igroup,i);
          ilist = glist[igroup];
          jlist = glist[jgroup];
          // delgroup() moved the last I group particle into slot i
          if (NEARCP) nn_move(nn_igroup,nn_jgroup,i,*ni);
          // this line needed if jgroup=igroup and delgroup() moved J particle
          if (jgroup == igroup && j == *ni) j = i;
        }

        // jpart may now be in different group or destroyed
        // if new group: reset ilist,jlist after addgroup() in case it realloced glist
        // if destroyed: delete from plist and group, add particle to deletion list

        if (jpart) {
          newgroup = species2group[jpart->ispecies];
          if (newgroup != jgroup) {
            addgroup(newgroup,jlist[j]);
            if (NEARCP && newgroup == igroup) {
              set_nn_group(*ni-1);
              nn_igroup = nn_last_partner_igroup;
              nn_jgroup = nn_last_partner_jgroup;
              nn_igroup[*ni-1] = 0;
            }
            delgroup(jgroup,j);
            ilist = glist[igroup];
            jlist = glist[jgroup];
            // delgroup() moved the last J group particle into slot j
            if (NEARCP) nn_move(nn_jgroup,nn_igroup,j,*nj);
          }

        } else {
          if (ndelete == maxdelete) {
            maxdelete += DELTADELETE;
            memory->grow(dellist,maxdelete,"collide:dellist");
          }
          pindex = jlist[j];
          dellist[ndelete++] = plist[pindex];

          delgroup(jgroup,j);

          plist[pindex] = plist[np-1];
          p2g[pindex][0] = p2g[np-1][0];
          p2g[pindex][1] = p2g[np-1][1];
          if (pindex < np-1) glist[p2g[pindex][0]][p2g[pindex][1]] = pindex;
          np--;

          if (NEARCP) nn_move(nn_jgroup,nn_igroup,j,*nj);
        }

        // if kpart created, add to plist and group list
        // kpart was just added to particle list, so index = nlocal-1
        // reset ilist,jlist after addgroup() in case it realloced
        // particles data struct may also have been realloced

        if (kpart) {
          newgroup = species2group[kpart->ispecies];

          if (NEARCP) {
            if (newgroup == igroup || newgroup == jgroup) {
              n = ngroup[newgroup];
              set_nn_group(n);
              nn_igroup = nn_last_partner_igroup;
              if (igroup == jgroup) nn_jgroup = nn_last_partner_igroup;
              else nn_jgroup = nn_last_partner_jgroup;
              if (newgroup == igroup) nn_igroup[n] = 0;
              if (newgroup == jgroup) nn_jgroup[n] = 0;
            }
          }

          if (np == npmax) {
            npmax += DELTAPART;
            memory->grow(plist,npmax,"collide:plist");
            memory->grow(p2g,npmax,2,"collide:p2g");
          }
          plist[np++] = particle->nlocal-1;

          addgroup(newgroup,np-1);
          ilist = glist[igroup];
          jlist = glist[jgroup];
          particles = particle->particles;
        }

        // test to exit attempt loop due to groups becoming too small

        if (*ni <= 1) {
          if (*ni == 0) break;
          if (igroup == jgroup) break;
        }
        if (*nj <= 1) {
          if (*nj == 0) break;
          if (igroup == jgroup) break;
        }
      }
    }
  }
}

/* ----------------------------------------------------------------------
   NTC algorithm for a single group with ambipolar approximation
------------------------------------------------------------------------- */

template < int GASTALLY > void Collide::collisions_one_ambipolar()
{
  int i,j,k,m,n,ip,np,nelectron,nptotal,ispecies,jspecies,tmp;
  int nattempt,reactflag;
  double attempt,volume;
  Particle::OnePart iorig,jorig;
  Particle::OnePart *ipart,*jpart,*kpart,*p,*ep;

  // ambipolar vectors

  int *ionambi = particle->eivec[particle->ewhich[index_ionambi]];
  double **velambi = particle->edarray[particle->ewhich[index_velambi]];

  // loop over cells I own

  Grid::ChildInfo *cinfo = grid->cinfo;

  Particle::OnePart *particles = particle->particles;
  int *next = particle->next;
  int nbytes = sizeof(Particle::OnePart);

  for (int icell = 0; icell < nglocal; icell++) {
    np = cinfo[icell].count;
    if (np <= 1) continue;

    ip = cinfo[icell].first;
    volume = cinfo[icell].volume / cinfo[icell].weight;
    if (volume == 0.0) error->one(FLERR,"Collision cell volume is zero");

    // setup particle list for this cell

    if (np > npmax) {
      while (np > npmax) npmax += DELTAPART;
      memory->destroy(plist);
      memory->create(plist,npmax,"collide:plist");
    }

    n = 0;
    while (ip >= 0) {
      plist[n++] = ip;
      ip = next[ip];
    }

    // setup elist of ionized electrons for this cell
    // create them in separate array since will never become real particles

    if (np >= maxelectron) {
      while (maxelectron < np) maxelectron += DELTAELECTRON;
      memory->sfree(elist);
      elist = (Particle::OnePart *)
        memory->smalloc((bigint) maxelectron*nbytes,"collide:elist");
    }

    // create electrons for ambipolar ions

    nelectron = 0;
    for (i = 0; i < np; i++) {
      if (ionambi[plist[i]]) {
        p = &particles[plist[i]];
        ep = &elist[nelectron];
        memcpy(ep,p,nbytes);
        memcpy(ep->v,velambi[plist[i]],3*sizeof(double));
        ep->ispecies = ambispecies;
        ep->erot = ep->evib = 0.0;
        nelectron++;
      }
    }

    // attempt = exact collision attempt count for all particles in cell
    // nptotal = includes neutrals, ions, electrons
    // nattempt = rounded attempt with RN

    nptotal = np + nelectron;
    attempt = attempt_collision(icell,nptotal,volume);
    nattempt = static_cast<int> (attempt);

    if (!nattempt) continue;
    nattempt_one += nattempt;

    // perform collisions
    // select random pair of particles, cannot be same
    // test if collision actually occurs
    // if chemistry occurs, exit attempt loop if group count goes to 0

    for (int iattempt = 0; iattempt < nattempt; iattempt++) {
      i = nptotal * random->uniform();
      j = nptotal * random->uniform();
      while (i == j) j = nptotal * random->uniform();

      // ipart,jpart = heavy particles or electrons

      if (i < np) ipart = &particles[plist[i]];
      else ipart = &elist[i-np];
      if (j < np) jpart = &particles[plist[j]];
      else jpart = &elist[j-np];

      // check for e/e pair
      // the ambipolar model has no electron/electron interaction, so this
      //   attempt performs no collision and must not be counted as one.
      //   counting it inflated Ncoll by the e/e fraction of all attempts,
      //   which made a single-group run disagree with the same problem run
      //   with the electrons in their own group, where the e/e group pair
      //   is skipped outright

      if (ipart->ispecies == ambispecies && jpart->ispecies == ambispecies)
        continue;

      // if particle I is electron
      // swap with J, since electron must be 2nd in any ambipolar reaction
      // just need to swap i/j, ipart/jpart
      // don't have to worry if an ambipolar ion is I or J

      if (ipart->ispecies == ambispecies) {
        tmp = i;
        i = j;
        j = tmp;
        p = ipart;
        ipart = jpart;
        jpart = p;
      }

      // test if collision actually occurs

      if (!test_collision(icell,0,0,ipart,jpart)) continue;

      // if recombination reaction is possible for this IJ pair
      // pick a 3rd particle to participate and set cell number density
      // unless boost factor turns it off, or there is no 3rd particle
      // 3rd particle cannot be an electron, so select from Np

      if (recombflag && recomb_ijflag[ipart->ispecies][jpart->ispecies]) {
        if (random->uniform() > react->recomb_boost_inverse)
          react->recomb_species = -1;
        else if (np == 1)
          react->recomb_species = -1;
        else if (np == 2 && jpart->ispecies != ambispecies)
          react->recomb_species = -1;
        else {
          k = np * random->uniform();
          while (k == i || k == j) k = np * random->uniform();
          react->recomb_part3 = &particles[plist[k]];
          react->recomb_species = react->recomb_part3->ispecies;
          react->recomb_density = np * update->fnum / volume;
        }
      }

      // perform collision
      // ijspecies = species before collision chemistry
      // if GASTALLY: tally prep with iorig/jorig, then trigger tally

      if (GASTALLY) {
        memcpy(&iorig,ipart,sizeof(Particle::OnePart));
        memcpy(&jorig,jpart,sizeof(Particle::OnePart));
      }

      jspecies = jpart->ispecies;
      if (j >= np) mark_elist_part(jpart);
      setup_collision(ipart,jpart);
      reactflag = perform_collision(ipart,jpart,kpart);
      elist_part = NULL;
      ncollide_one++;

      if (GASTALLY)
        for (m = 0; m < ngas_tally; m++)
          glist_active[m]->gas_tally(icell,reactflag,
                                     &iorig,&jorig,ipart,jpart,kpart);

      if (reactflag) nreact_one++;
      else continue;

      // reset ambipolar ion flags due to collision
      // must do now before particle count reset below can break out of loop
      // first reset ionambi if kpart was added since ambi_reset() uses it

      if (kpart) ionambi = particle->eivec[particle->ewhich[index_ionambi]];
      if (jspecies == ambispecies)
        ambi_reset(plist[i],-1,jspecies,ipart,jpart,kpart,ionambi);
      else
        ambi_reset(plist[i],plist[j],jspecies,ipart,jpart,kpart,ionambi);

      // if kpart created:
      // particles and custom data structs may have been realloced by kpart
      // add kpart to plist or elist
      // kpart was just added to particle list, so index = nlocal-1
      // must come before jpart code below since it modifies nlocal

      if (kpart) {
        particles = particle->particles;
        ionambi = particle->eivec[particle->ewhich[index_ionambi]];
        velambi = particle->edarray[particle->ewhich[index_velambi]];

        if (kpart->ispecies != ambispecies) {
          if (np == npmax) {
            npmax += DELTAPART;
            memory->grow(plist,npmax,"collide:plist");
          }
          plist[np++] = particle->nlocal-1;

        } else {
          if (nelectron == maxelectron) {
            maxelectron += DELTAELECTRON;
            elist = (Particle::OnePart *)
              memory->srealloc(elist,(bigint) maxelectron*nbytes,"collide:elist");
            // repoint jpart if it is an electron in the realloced elist
            if (jpart && j >= np) jpart = &elist[j-np];
          }
          ep = &elist[nelectron];
          memcpy(ep,kpart,nbytes);
          ep->ispecies = ambispecies;
          nelectron++;
          particle->nlocal--;
        }
      }

      // if jpart exists, was originally not an electron, now is an electron:
      //   ionization reaction converted 2 neutrals to one ion
      //   add to elist, remove from plist, flag J for deletion
      // if jpart exists, was originally an electron, now is not an electron:
      //   exchange reaction converted ion + electron to two neutrals
      //   add neutral J to master particle list, remove from elist, add to plist
      // if jpart destroyed, was an electron:
      //   recombination reaction converted ion + electron to one neutral
      //   remove electron from elist
      // else if jpart destroyed:
      //   non-ambipolar recombination reaction
      //   remove from plist, flag J for deletion

      if (jpart) {
        if (jspecies != ambispecies && jpart->ispecies == ambispecies) {
          if (nelectron == maxelectron) {
            maxelectron += DELTAELECTRON;
            elist = (Particle::OnePart *)
              memory->srealloc(elist,(bigint) maxelectron*nbytes,"collide:elist");
          }
          ep = &elist[nelectron];
          memcpy(ep,jpart,nbytes);
          ep->ispecies = ambispecies;
          nelectron++;
          jpart = NULL;

        } else if (jspecies == ambispecies && jpart->ispecies != ambispecies) {
          int reallocflag = particle->add_particle();
          if (reallocflag) {
            particles = particle->particles;
            ionambi = particle->eivec[particle->ewhich[index_ionambi]];
            velambi = particle->edarray[particle->ewhich[index_velambi]];
          }

          int index = particle->nlocal-1;
          memcpy(&particles[index],jpart,nbytes);
          particles[index].id = MAXSMALLINT*random->uniform();
          elist_to_particle(index);

          if (nelectron-1 != j-np) memcpy(&elist[j-np],&elist[nelectron-1],nbytes);
          nelectron--;

          if (np == npmax) {
            npmax += DELTAPART;
            memory->grow(plist,npmax,"collide:plist");
          }
          plist[np++] = index;
        }
      }

      if (!jpart && jspecies == ambispecies) {
        if (nelectron-1 != j-np) memcpy(&elist[j-np],&elist[nelectron-1],nbytes);
        nelectron--;

      } else if (!jpart) {
        if (ndelete == maxdelete) {
          maxdelete += DELTADELETE;
          memory->grow(dellist,maxdelete,"collide:dellist");
        }
        dellist[ndelete++] = plist[j];
        plist[j] = plist[np-1];
        np--;
      }

      // update particle counts
      // quit if no longer enough particles for another collision

      nptotal = np + nelectron;
      if (nptotal < 2) break;
    }

    // done with collisions/chemistry for one grid cell
    // recombine ambipolar ions with their matching electrons
    //   by copying electron velocity into velambi
    // which ion is combined with which electron does not matter
    // error if ion count does not match electron count

    int melectron = 0;
    for (n = 0; n < np; n++) {
      i = plist[n];
      if (ionambi[i]) {
        if (melectron < nelectron) {
          ep = &elist[melectron];
          memcpy(velambi[i],ep->v,3*sizeof(double));
        }
        melectron++;
      }
    }
    if (melectron != nelectron)
      error->one(FLERR,"Collisions in cell did not conserve electron count");
  }
}

/* ----------------------------------------------------------------------
   NTC algorithm for multiple groups with ambipolar approximation
   loop over pairs of groups, pre-compute # of attempts per group pair
------------------------------------------------------------------------- */

template < int GASTALLY > void Collide::collisions_group_ambipolar()
{
  int i,j,k,m,n,ii,jj,ip,np,isp,ng;
  int pindex,ipair,igroup,jgroup,newgroup,ispecies,jspecies,tmp;
  int nattempt,reactflag,nelectron;
  int *ni,*nj,*ilist,*jlist,*tmpvec;
  double attempt,volume;
  Particle::OnePart iorig,jorig;
  Particle::OnePart *ipart,*jpart,*kpart,*p,*ep;

  // ambipolar vectors

  int *ionambi = particle->eivec[particle->ewhich[index_ionambi]];
  double **velambi = particle->edarray[particle->ewhich[index_velambi]];

  // loop over cells I own

  Grid::ChildInfo *cinfo = grid->cinfo;

  Particle::OnePart *particles = particle->particles;
  int *next = particle->next;
  int nbytes = sizeof(Particle::OnePart);
  int *species2group = mixture->species2group;
  int egroup = species2group[ambispecies];

  for (int icell = 0; icell < nglocal; icell++) {
    np = cinfo[icell].count;
    if (np <= 1) continue;

    ip = cinfo[icell].first;
    volume = cinfo[icell].volume / cinfo[icell].weight;
    if (volume == 0.0) error->one(FLERR,"Collision cell volume is zero");

    // reallocate plist and p2g if necessary

    if (np > npmax) {
      while (np > npmax) npmax += DELTAPART;
      memory->destroy(plist);
      memory->create(plist,npmax,"collide:plist");
      memory->destroy(p2g);
      memory->create(p2g,npmax,2,"collide:p2g");
    }

    // setup elist of ionized electrons for this cell
    // create them in separate array since will never become real particles

    if (np >= maxelectron) {
      while (maxelectron < np) maxelectron += DELTAELECTRON;
      memory->sfree(elist);
      elist = (Particle::OnePart *)
        memory->smalloc((bigint) maxelectron*nbytes,"collide:elist");
    }

    // plist = particle list for entire cell
    // glist[igroup][i] = index in plist of Ith particle in Igroup
    // ngroup[igroup] = particle count in Igroup
    // p2g[i][0] = Igroup for Ith particle in plist
    // p2g[i][1] = index within glist[igroup] of Ith particle in plist
    // also populate elist with ionized electrons, now separated from ions
    // ngroup[egroup] = nelectron

    for (i = 0; i < ngroups; i++) ngroup[i] = 0;
    n = 0;
    nelectron = 0;

    while (ip >= 0) {
      isp = particles[ip].ispecies;
      igroup = species2group[isp];
      if (ngroup[igroup] == maxgroup[igroup]) {
        maxgroup[igroup] += DELTAPART;
        memory->grow(glist[igroup],maxgroup[igroup],"collide:glist");
      }
      ng = ngroup[igroup];
      glist[igroup][ng] = n;
      p2g[n][0] = igroup;
      p2g[n][1] = ng;
      plist[n] = ip;
      ngroup[igroup]++;

      if (ionambi[ip]) {
        p = &particles[ip];
        ep = &elist[nelectron];
        memcpy(ep,p,nbytes);
        memcpy(ep->v,velambi[ip],3*sizeof(double));
        ep->ispecies = ambispecies;
        ep->erot = ep->evib = 0.0;
        nelectron++;

        if (ngroup[egroup] == maxgroup[egroup]) {
          maxgroup[egroup] += DELTAPART;
          memory->grow(glist[egroup],maxgroup[egroup],"collide:grouplist");
        }
        ng = ngroup[egroup];
        glist[egroup][ng] = nelectron-1;
        ngroup[egroup]++;
      }

      n++;
      ip = next[ip];
    }

    // attempt = exact collision attempt count for a pair of groups
    // double loop over N^2 / 2 pairs of groups
    // temporarily include nelectrons in count for egroup
    // nattempt = rounded attempt with RN
    // NOTE: not using RN for rounding of nattempt
    // gpair = list of group pairs when nattempt > 0
    //         flip igroup/jgroup if igroup = egroup
    // egroup/egroup collisions are not included in gpair

    npair = 0;
    for (igroup = 0; igroup < ngroups; igroup++)
      for (jgroup = igroup; jgroup < ngroups; jgroup++) {
        if (igroup == egroup && jgroup == egroup) continue;
        // electron group is always the J group of the pair, so flip
        //   igroup/jgroup before computing the attempt count, so that it
        //   uses the same vremax/remain entries which test_collision() updates

        if (igroup == egroup) {
          gpair[npair][0] = jgroup;
          gpair[npair][1] = igroup;
        } else {
          gpair[npair][0] = igroup;
          gpair[npair][1] = jgroup;
        }

        attempt = attempt_collision(icell,gpair[npair][0],gpair[npair][1],
                                    volume);
        nattempt = static_cast<int> (attempt);

        if (nattempt) {
          gpair[npair][2] = nattempt;
          nattempt_one += nattempt;
          npair++;
        }
      }

    // perform collisions for each pair of groups in gpair list
    // select random particle in each group
    // if igroup = jgroup, cannot be same particle
    // test if collision actually occurs
    // if chemistry occurs, move output I,J,K particles to new group lists
    // if chemistry occurs, exit attempt loop if group counts become too small
    // Ni and Nj are pointers to value in ngroup vector
    //   b/c need to stay current as chemistry occurs
    // NOTE: OK to use pre-computed nattempt when Ngroup may have changed via react?

    for (ipair = 0; ipair < npair; ipair++) {
      igroup = gpair[ipair][0];
      jgroup = gpair[ipair][1];
      nattempt = gpair[ipair][2];

      ni = &ngroup[igroup];
      nj = &ngroup[jgroup];
      ilist = glist[igroup];
      jlist = glist[jgroup];

      // re-test for no possible attempts
      // could have changed due to reactions in previous group pairs

      if (*ni == 0 || *nj == 0) continue;
      if (igroup == jgroup && *ni == 1) continue;

      for (int iattempt = 0; iattempt < nattempt; iattempt++) {
        i = *ni * random->uniform();
        j = *nj * random->uniform();
        if (igroup == jgroup)
          while (i == j) j = *nj * random->uniform();

        // ipart/jpart can be from particles or elist

        if (igroup == egroup) ipart = &elist[i];
        else ipart = &particles[plist[ilist[i]]];
        if (jgroup == egroup) jpart = &elist[j];
        else jpart = &particles[plist[jlist[j]]];

        // NOTE: unlike single group, no possibility of e/e collision
        //       means collision stats may be different

        //if (ipart->ispecies == ambispecies && jpart->ispecies == ambispecies) {
        //  ncollide_one++;
        //  continue;
        //}

        // test if collision actually occurs

        if (!test_collision(icell,igroup,jgroup,ipart,jpart)) continue;

        // if recombination reaction is possible for this IJ pair
        // pick a 3rd particle to participate and set cell number density
        // unless boost factor turns it off, or there is no 3rd particle
        // 3rd particle will never be an electron since plist has no electrons
        // if jgroup == egroup, no need to check k for match to jj,
        //   so 2 particles in plist suffice

        if (recombflag && recomb_ijflag[ipart->ispecies][jpart->ispecies]) {
          if (random->uniform() > react->recomb_boost_inverse)
            react->recomb_species = -1;
          else if (np == 1)
            react->recomb_species = -1;
          else if (np == 2 && jgroup != egroup)
            react->recomb_species = -1;
          else {
            ii = ilist[i];
            if (jgroup == egroup) jj = -1;
            else jj = jlist[j];
            k = np * random->uniform();
            while (k == ii || k == jj) k = np * random->uniform();
            react->recomb_part3 = &particles[plist[k]];
            react->recomb_species = react->recomb_part3->ispecies;
            react->recomb_density = np * update->fnum / volume;
          }
        }

        // perform collision
        // ijspecies = species before collision chemistry
        // if GASTALLY: tally prep with iorig/jorig, then trigger tally

        if (GASTALLY) {
          memcpy(&iorig,ipart,sizeof(Particle::OnePart));
          memcpy(&jorig,jpart,sizeof(Particle::OnePart));
        }

        ispecies = ipart->ispecies;
        jspecies = jpart->ispecies;
        if (jgroup == egroup) mark_elist_part(jpart);
        setup_collision(ipart,jpart);
        reactflag = perform_collision(ipart,jpart,kpart);
        elist_part = NULL;
        ncollide_one++;

        if (GASTALLY)
          for (m = 0; m < ngas_tally; m++)
            glist_active[m]->gas_tally(icell,reactflag,
                                       &iorig,&jorig,ipart,jpart,kpart);

        if (reactflag) nreact_one++;
        else continue;

        // reset ambipolar ion flags due to reaction
        // must do now before group reset below can break out of loop
        // first reset ionambi if kpart was added since ambi_reset() uses it

        if (kpart) ionambi = particle->eivec[particle->ewhich[index_ionambi]];
        if (jgroup == egroup)
          ambi_reset(plist[ilist[i]],-1,jspecies,ipart,jpart,kpart,ionambi);
        else
          ambi_reset(plist[ilist[i]],plist[jlist[j]],jspecies,
                     ipart,jpart,kpart,ionambi);

        // ipart may now be in different group
        // reset ilist,jlist after addgroup() in case it realloced glist

        newgroup = species2group[ipart->ispecies];
        if (newgroup != igroup) {
          addgroup(newgroup,ilist[i]);
          delgroup(igroup,i);
          ilist = glist[igroup];
          jlist = glist[jgroup];
          // this line needed if jgroup=igroup and delgroup() moved J particle
          if (jlist == ilist && j == *ni) j = i;
        }

        // if kpart created:
        // particles and custom data structs may have been realloced by kpart
        // add kpart to plist or elist and to group
        // kpart was just added to particle list, so index = nlocal-1
        // must come before jpart code below since it modifies nlocal

        if (kpart) {
          particles = particle->particles;
          ionambi = particle->eivec[particle->ewhich[index_ionambi]];
          velambi = particle->edarray[particle->ewhich[index_velambi]];

          newgroup = species2group[kpart->ispecies];

          if (newgroup != egroup) {
            if (np == npmax) {
              npmax += DELTAPART;
              memory->grow(plist,npmax,"collide:plist");
              memory->grow(p2g,npmax,2,"collide:p2g");
            }
            plist[np++] = particle->nlocal-1;
            addgroup(newgroup,np-1);
            ilist = glist[igroup];
            jlist = glist[jgroup];

          } else {
            if (nelectron == maxelectron) {
              maxelectron += DELTAELECTRON;
              elist = (Particle::OnePart *)
                memory->srealloc(elist,(bigint) maxelectron*nbytes,"collide:elist");
              // repoint jpart if it is an electron in the realloced elist
              if (jpart && jgroup == egroup) jpart = &elist[j];
            }
            ep = &elist[nelectron];
            memcpy(ep,kpart,nbytes);
            ep->ispecies = ambispecies;
            nelectron++;
            particle->nlocal--;

            if (ngroup[egroup] == maxgroup[egroup]) {
              maxgroup[egroup] += DELTAPART;
              memory->grow(glist[egroup],maxgroup[egroup],"collide:grouplist");
            }
            ng = ngroup[egroup];
            glist[egroup][ng] = nelectron-1;
            ngroup[egroup]++;
          }
        }

        // jpart may now be in a different group or destroyed
        // if jpart exists, now in a different group, neither group is egroup:
        //   add/del group, reset ilist,jlist after addgroup() in case glist realloced
        // if jpart exists, was originally not an electron, now is an electron:
        //   ionization reaction converted 2 neutrals to one ion
        //   add to elist, remove from plist, flag J for deletion
        // if jpart exists, was originally an electron, now is not an electron:
        //   exchange reaction converted ion + electron to two neutrals
        //   add neutral J to master particle list, remove from elist, add to plist
        // if jpart destroyed, was an electron:
        //   recombination reaction converted ion + electron to one neutral
        //   remove electron from elist
        // else if jpart destroyed:
        //   non-ambipolar recombination reaction
        //   remove from plist and group, add particle to deletion list

        if (jpart) {
          newgroup = species2group[jpart->ispecies];

          if (newgroup == jgroup) {
            // nothing to do

          } else if (jgroup != egroup && newgroup != egroup) {
            addgroup(newgroup,jlist[j]);
            delgroup(jgroup,j);
            ilist = glist[igroup];
            jlist = glist[jgroup];

          } else if (jgroup != egroup && jpart->ispecies == ambispecies) {
            if (nelectron == maxelectron) {
              maxelectron += DELTAELECTRON;
              elist = (Particle::OnePart *)
                memory->srealloc(elist,(bigint) maxelectron*nbytes,"collide:elist");
            }
            ep = &elist[nelectron];
            memcpy(ep,jpart,nbytes);
            ep->ispecies = ambispecies;
            nelectron++;

            if (ngroup[egroup] == maxgroup[egroup]) {
              maxgroup[egroup] += DELTAPART;
              memory->grow(glist[egroup],maxgroup[egroup],"collide:grouplist");
            }
            ng = ngroup[egroup];
            glist[egroup][ng] = nelectron-1;
            ngroup[egroup]++;

            jpart = NULL;

          } else if (jgroup == egroup && jpart->ispecies != ambispecies) {
            int reallocflag = particle->add_particle();
            if (reallocflag) {
              particles = particle->particles;
              ionambi = particle->eivec[particle->ewhich[index_ionambi]];
              velambi = particle->edarray[particle->ewhich[index_velambi]];
            }

            int index = particle->nlocal-1;
            memcpy(&particles[index],jpart,nbytes);
            particles[index].id = MAXSMALLINT*random->uniform();
            elist_to_particle(index);

            if (nelectron-1 != j) memcpy(&elist[j],&elist[nelectron-1],nbytes);
            nelectron--;
            ngroup[egroup]--;

            if (np == npmax) {
              npmax += DELTAPART;
              memory->grow(plist,npmax,"collide:plist");
              memory->grow(p2g,npmax,2,"collide:p2g");
            }
            plist[np++] = index;
            addgroup(newgroup,np-1);
            ilist = glist[igroup];
            jlist = glist[jgroup];
          }
        }

        if (!jpart && jspecies == ambispecies) {
          if (nelectron-1 != j) memcpy(&elist[j],&elist[nelectron-1],nbytes);
          nelectron--;
          ngroup[egroup]--;

        } else if (!jpart) {
          if (ndelete == maxdelete) {
            maxdelete += DELTADELETE;
            memory->grow(dellist,maxdelete,"collide:dellist");
          }
          pindex = jlist[j];
          dellist[ndelete++] = plist[pindex];

          delgroup(jgroup,j);

          plist[pindex] = plist[np-1];
          p2g[pindex][0] = p2g[np-1][0];
          p2g[pindex][1] = p2g[np-1][1];
          if (pindex < np-1) glist[p2g[pindex][0]][p2g[pindex][1]] = pindex;
          np--;
        }

        // test to exit attempt loop due to groups becoming too small

        if (*ni <= 1) {
          if (*ni == 0) break;
          if (igroup == jgroup) break;
        }
        if (*nj <= 1) {
          if (*nj == 0) break;
          if (igroup == jgroup) break;
        }
      }
    }

    // done with collisions/chemistry for one grid cell
    // recombine ambipolar ions with their matching electrons
    //   by copying electron velocity into velambi
    // which ion is combined with which electron does not matter
    // error if do not use all nelectrons in cell

    int melectron = 0;
    for (n = 0; n < np; n++) {
      i = plist[n];
      if (ionambi[i]) {
        if (melectron < nelectron) {
          ep = &elist[melectron];
          memcpy(velambi[i],ep->v,3*sizeof(double));
        }
        melectron++;
      }
    }
    if (melectron != nelectron)
      error->one(FLERR,"Collisions in cell did not conserve electron count");
  }
}

/* ----------------------------------------------------------------------
   electron P in elist is about to collide as particle J
   a reaction may turn it into a species with discrete vib modes,
     vibmode_levels() then stores its levels in elist_vibmode
------------------------------------------------------------------------- */

void Collide::mark_elist_part(Particle::OnePart *p)
{
  elist_part = p;
  for (int m = 0; m < Particle::MAXVIBMODE; m++) elist_vibmode[m] = 0;
}

/* ----------------------------------------------------------------------
   a reaction turned an electron in elist into a neutral, which the caller
     copied to the new particle INDEX
   the slot may still hold custom values of a deleted particle, zero them,
     which also sets ionambi = 0 for the neutral
   then set its vibmode levels from elist_vibmode
------------------------------------------------------------------------- */

void Collide::elist_to_particle(int index)
{
  particle->zero_custom(index);

  if (vibstyle != DISCRETE || index_vibmode < 0) return;

  int nmode = particle->species[particle->particles[index].ispecies].nvibmode;
  int *vibmode = particle->eiarray[particle->ewhich[index_vibmode]][index];
  for (int m = 0; m < nmode; m++) vibmode[m] = elist_vibmode[m];
}

/* ----------------------------------------------------------------------
   reset ionambi flags if ambipolar reaction occurred
   this operates independent of cell particle counts and plist/elist data structs
     caller will adjust those after this method returns
   i/j = indices of I,J reactants
   isp/jsp = pre-reaction species of I,J
     both will not be electrons, if one is electron it will be jsp
   reactants i,j and isp/jsp will always be in order listed below
   products ip,jp,kp will always be in order listed below
   logic must be valid for all ambipolar AND non-ambipolar reactions
   check for versions of 2 -> 3: dissociation or ionization
     reactions with an electron have J reactant = electron
     D: AB + e -> A + e + B
        if I reactant = neutral and K product not electron:
        set K product = neutral
     D: AB+ + e -> A+ + e + B
        if I reactant = ion:
        set K product = neutral
     I: A + e -> A+ + e + e
        if I reactant = neutral and K product = electron:
        set I product = ion
     D: AB + C+ -> A + C+ + B (ambipolar ion C+ as third body)
        no electron involved, so I/J reactant order is not canonical:
        sync I/J/K product ion flags to their post-reaction species
     all other 2 -> 3 cases (no electron), sync ion flags to species
   check for 4 versions of 2 -> 2: ionization or exchange
     I: A + B -> AB+ + e
        if J product = electron:
        set I product to ion
     E: AB+ + e -> A + B
        if I reactant = ion and J reactant = elecrton
        set I/J products to neutral
     E: AB+ + C -> A + BC+
        if I reactant = ion:
        set I/J products to neutral/ion
     E: C + AB+ -> A + BC+
        if J reactant = ion:
        nothing to change for products
     all other 2 -> 2 cases, no changes
   check for versions of 2 -> 1: recombination
     R: A+ + e -> A
        if ej = elec, set I product to neutral
     R: A + B + C+ -> AB + C+ (ambipolar ion C+ as inert third body)
        third body is a spectator (recomb_part3), not modified here
     all other 2 -> 1 cases (no electron), sync I product flag to its species
   WARNING:
     do not index by I,J if could be e, since may be negative I,J index
     do not access ionambi if could be e, since e may be in elist
------------------------------------------------------------------------- */

void Collide::ambi_reset(int i, int j, int jsp,
                         Particle::OnePart *ip, Particle::OnePart *jp,
                         Particle::OnePart *kp, int *ionambi)
{
  int e = ambispecies;

  // 2 reactants become 3 products
  // in all ambi reactions with an electron reactant, it is J

  if (kp) {
    int k = particle->nlocal-1;

    // no electron reactant: I/J order is not canonical if an ion is the
    // third body (e.g. AB + C+ -> A + C+ + B), so sync each product's
    // ion flag to its post-reaction species
    // also correct for all-neutral dissociation, where flags stay 0

    if (jsp != e) {
      ionambi[i] = ions[ip->ispecies];
      ionambi[j] = ions[jp->ispecies];
      ionambi[k] = ions[kp->ispecies];
      return;
    }

    ionambi[k] = 0;
    if (ionambi[i]) {                // nothing to change
    } else if (kp->ispecies == e) {
      ionambi[i] = 1;                // 1st reactant is now 1st product ion
    }

  // 2 reactants become 2 products
  // ambi reaction if J product is electron or either reactant is ion

  } else if (jp) {
    if (jp->ispecies == e) {
      ionambi[i] = 1;         // 1st reactant is now 1st product ion
    } else if (ionambi[i] && jsp == e) {
      ionambi[i] = 0;         // 1st reactant is now 1st product neutral
    } else if (ionambi[i]) {
      ionambi[i] = 0;         // 1st reactant is now 1st product neutral
      ionambi[j] = 1;         // 2nd reactant is now 2nd product ion
    }

  // 2 reactants become 1 product
  // ambi reaction if J reactant is electron

  } else if (!jp) {
    if (jsp == e) ionambi[i] = 0;   // R: A+ + e -> A, 1st product neutral
    else ionambi[i] = ions[ip->ispecies];  // sync surviving product to species
  }
}

/* ---------------------------------------------------------------------- */

void Collide::modify_params(int narg, char **arg)
{
  if (narg == 0) error->all(FLERR,"Illegal collide_modify command");

  int iarg = 0;
  while (iarg < narg) {
    if (strcmp(arg[iarg],"vremax") == 0) {
      if (iarg+3 > narg) error->all(FLERR,"Illegal collide_modify command");
      vre_every = atoi(arg[iarg+1]);
      if (vre_every < 0) error->all(FLERR,"Illegal collide_modify command");
      if (strcmp(arg[iarg+2],"yes") == 0) vre_start = 1;
      else if (strcmp(arg[iarg+2],"no") == 0) vre_start = 0;
      else error->all(FLERR,"Illegal collide_modify command");
      iarg += 3;
    } else if (strcmp(arg[iarg],"remain") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide_modify command");
      if (strcmp(arg[iarg+1],"yes") == 0) remainflag = 1;
      else if (strcmp(arg[iarg+1],"no") == 0) remainflag = 0;
      else error->all(FLERR,"Illegal collide_modify command");
      iarg += 2;
    } else if (strcmp(arg[iarg],"rotate") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide_modify command");
      if (strcmp(arg[iarg+1],"no") == 0) rotstyle = NONE;
      // not yet supported
      //else if (strcmp(arg[iarg+1],"discrete") == 0) rotstyle = DISCRETE;
      else if (strcmp(arg[iarg+1],"smooth") == 0) rotstyle = SMOOTH;
      else error->all(FLERR,"Illegal collide_modify command");
      iarg += 2;
    } else if (strcmp(arg[iarg],"vibrate") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide_modify command");
      if (strcmp(arg[iarg+1],"no") == 0) vibstyle = NONE;
      else if (strcmp(arg[iarg+1],"discrete") == 0) vibstyle = DISCRETE;
      else if (strcmp(arg[iarg+1],"smooth") == 0) vibstyle = SMOOTH;
      else error->all(FLERR,"Illegal collide_modify command");
      iarg += 2;
    } else if (strcmp(arg[iarg],"ambipolar") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide_modify command");
      if (strcmp(arg[iarg+1],"no") == 0) ambiflag = 0;
      else if (strcmp(arg[iarg+1],"yes") == 0) ambiflag = 1;
      else error->all(FLERR,"Illegal collide_modify command");
      iarg += 2;
    } else if (strcmp(arg[iarg],"partners") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide_modify command");
      if (strcmp(arg[iarg+1],"random") == 0) {
        nearcp = 0;
        subcellflag = 0;
        iarg += 2;
      } else if (strcmp(arg[iarg+1],"nearcp") == 0) {
        if (iarg+3 > narg) error->all(FLERR,"Illegal collide_modify command");
        nearcp = 1;
        subcellflag = 0;
        nearlimit = atoi(arg[iarg+2]);
        if (nearlimit <= 0) error->all(FLERR,"Illegal collide_modify command");
        iarg += 3;
      } else if (strcmp(arg[iarg+1],"subcell") == 0) {
        nearcp = 0;
        subcellflag = 1;
        iarg += 2;
      } else error->all(FLERR,"Illegal collide_modify command");

    // nearcp is deprecated, superseded by the partners keyword
    // nearcp yes Nlimit = partners nearcp Nlimit
    // nearcp no Nlimit  = partners random

    } else if (strcmp(arg[iarg],"nearcp") == 0) {
      if (iarg+3 > narg) error->all(FLERR,"Illegal collide_modify command");
      if (strcmp(arg[iarg+1],"yes") == 0) nearcp = 1;
      else if (strcmp(arg[iarg+1],"no") == 0) nearcp = 0;
      else error->all(FLERR,"Illegal collide_modify command");
      nearlimit = atoi(arg[iarg+2]);
      if (nearcp && nearlimit <= 0)
        error->all(FLERR,"Illegal collide_modify command");
      subcellflag = 0;
      iarg += 3;
    } else if (strcmp(arg[iarg],"scheme") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide_modify command");
      if (strcmp(arg[iarg+1],"ntc") == 0) mcflag = 0;
      else if (strcmp(arg[iarg+1],"mcf") == 0) mcflag = 1;
      else error->all(FLERR,"Illegal collide_modify command");
      iarg += 2;

    } else error->all(FLERR,"Illegal collide_modify command");
  }
}

/* ----------------------------------------------------------------------
   reset vremax to initial species-based values
   reset remain to 0.0
------------------------------------------------------------------------- */

void Collide::reset_vremax()
{
  for (int icell = 0; icell < nglocal; icell++)
    for (int igroup = 0; igroup < ngroups; igroup++)
      for (int jgroup = 0; jgroup < ngroups; jgroup++) {
        vremax[icell][igroup][jgroup] = vremax_initial[igroup][jgroup];
        if (remainflag) remain[icell][igroup][jgroup] = 0.0;
      }
}

/* ----------------------------------------------------------------------
   pack icell values for per-cell arrays into buf
   if icell is a split cell, also pack all sub cell values
   return byte count of amount packed
   if memflag, only return count, do not fill buf
   NOTE: why packing/unpacking parent cell if a split cell?
------------------------------------------------------------------------- */

int Collide::pack_grid_one(int icell, char *buf, int memflag)
{
  int nbytes = ngroups*ngroups*sizeof(double);

  Grid::ChildCell *cells = grid->cells;

  int n;
  if (remainflag) {
    if (memflag) {
      memcpy(buf,&vremax[icell][0][0],nbytes);
      memcpy(&buf[nbytes],&remain[icell][0][0],nbytes);
    }
    n = 2*nbytes;
  } else {
    if (memflag) memcpy(buf,&vremax[icell][0][0],nbytes);
    n = nbytes;
  }

  if (cells[icell].nsplit > 1) {
    int isplit = cells[icell].isplit;
    int nsplit = cells[icell].nsplit;
    for (int i = 0; i < nsplit; i++) {
      int m = grid->sinfo[isplit].csubs[i];
      if (remainflag) {
        if (memflag) {
          memcpy(&buf[n],&vremax[m][0][0],nbytes);
          n += nbytes;
          memcpy(&buf[n],&remain[m][0][0],nbytes);
          n += nbytes;
        } else n += 2*nbytes;
      } else {
        if (memflag) memcpy(&buf[n],&vremax[m][0][0],nbytes);
        n += nbytes;
      }
    }
  }

  return n;
}

/* ----------------------------------------------------------------------
   unpack icell values for per-cell arrays from buf
   if icell is a split cell, also unpack all sub cell values
   return byte count of amount unpacked
------------------------------------------------------------------------- */

int Collide::unpack_grid_one(int icell, char *buf)
{
  int nbytes = ngroups*ngroups*sizeof(double);

  Grid::ChildCell *cells = grid->cells;
  Grid::SplitInfo *sinfo = grid->sinfo;

  grow_percell(1);
  memcpy(&vremax[icell][0][0],buf,nbytes);
  int n = nbytes;
  if (remainflag) {
    memcpy(&remain[icell][0][0],&buf[n],nbytes);
    n += nbytes;
  }
  nglocal++;

  if (cells[icell].nsplit > 1) {
    int isplit = cells[icell].isplit;
    int nsplit = cells[icell].nsplit;
    grow_percell(nsplit);
    for (int i = 0; i < nsplit; i++) {
      int m = sinfo[isplit].csubs[i];
      memcpy(&vremax[m][0][0],&buf[n],nbytes);
      n += nbytes;
      if (remainflag) {
        memcpy(&remain[m][0][0],&buf[n],nbytes);
        n += nbytes;
      }
    }
    nglocal += nsplit;
  }

  return n;
}

/* ----------------------------------------------------------------------
   copy per-cell collision info from Icell to Jcell
   called whenever a grid cell is removed from this processor's list
   caller checks that Icell != Jcell
------------------------------------------------------------------------- */

void Collide::copy_grid_one(int icell, int jcell)
{
  int nbytes = ngroups*ngroups*sizeof(double);

  memcpy(&vremax[jcell][0][0],&vremax[icell][0][0],nbytes);
  if (remainflag)
    memcpy(&remain[jcell][0][0],&remain[icell][0][0],nbytes);
}

/* ----------------------------------------------------------------------
   reset final grid cell count after grid cell removals
------------------------------------------------------------------------- */

void Collide::reset_grid_count(int nlocal)
{
  nglocal = nlocal;
}

/* ----------------------------------------------------------------------
   add a grid cell
   called when a grid cell is added to this processor's list
   initialize values to 0.0
------------------------------------------------------------------------- */

void Collide::add_grid_one()
{
  grow_percell(1);

  for (int igroup = 0; igroup < ngroups; igroup++)
    for (int jgroup = 0; jgroup < ngroups; jgroup++) {
      vremax[nglocal][igroup][jgroup] = vremax_initial[igroup][jgroup];
      if (remainflag || remain) remain[nglocal][igroup][jgroup] = 0.0;
    }

  nglocal++;
}

/* ----------------------------------------------------------------------
   reinitialize per-cell arrays due to grid cell adaptation
   count of owned grid cells has changed
   called from adapt_grid
------------------------------------------------------------------------- */

void Collide::adapt_grid()
{
  int nglocal_old = nglocal;
  nglocal = grid->nlocal;

  // reallocate vremax and remain
  // initialize only new added locations
  // this leaves vremax/remain for non-adapted cells the same

  nglocalmax = nglocal;
  memory->grow(vremax,nglocalmax,ngroups,ngroups,"collide:vremax");
  if (remainflag || remain)
    memory->grow(remain,nglocalmax,ngroups,ngroups,"collide:remain");

  for (int icell = nglocal_old; icell < nglocal; icell++)
    for (int igroup = 0; igroup < ngroups; igroup++)
      for (int jgroup = 0; jgroup < ngroups; jgroup++) {
        vremax[icell][igroup][jgroup] = vremax_initial[igroup][jgroup];
        if (remainflag || remain) remain[icell][igroup][jgroup] = 0.0;
      }
}

/* ----------------------------------------------------------------------
   insure per-cell arrays are allocated long enough for N new cells
------------------------------------------------------------------------- */

void Collide::grow_percell(int n)
{
  if (nglocal+n < nglocalmax || !ngroups) return;
  while (nglocal+n >= nglocalmax) nglocalmax += DELTAGRID;
  memory->grow(vremax,nglocalmax,ngroups,ngroups,"collide:vremax");
  if (remainflag || remain)
    memory->grow(remain,nglocalmax,ngroups,ngroups,"collide:remain");
}

/* ----------------------------------------------------------------------
   for particle I, find collision partner J via near neighbor algorithm
   returns a J neighbor, even if not that near, or -1 to skip the
     attempt if the random starting J is a clone of I
   near neighbor algorithm:
     check up to nearlimit particles, starting with random particle
     as soon as find one within distance moved by particle I, return it
     else return the closest one found
     also exclude an I,J pair if both most recently collided with each other
   this version is for single group collisions
------------------------------------------------------------------------- */

int Collide::find_nn(int i, int np)
{
  int jneigh;
  double dx,dy,dz,rsq;
  double *xj;

  // if np = 2, just return J = non-I particle
  // np is never < 2

  if (np == 2) return (i+1) % 2;

  Particle::OnePart *ipart,*jpart;
  Particle::OnePart *particles = particle->particles;
  double dt = update->dt;

  // thresh = distance particle I moves in this timestep

  ipart = &particles[plist[i]];
  double *vi = ipart->v;
  double *xi = ipart->x;
  double threshsq =  dt*dt * (vi[0]*vi[0]+vi[1]*vi[1]+vi[2]*vi[2]);
  double minrsq = BIG;

  // nlimit = max # of J candidates to consider

  int nlimit = MIN(nearlimit,np-1);
  int count = 0;

  // pick a random starting J
  // jneigh = collision partner when exit loop
  //   set to initial J as default in case no Nlimit J meets criteria

  int j = np * random->uniform();
  while (i == j) j = np * random->uniform();
  jneigh = j;

  // if the random starting J is a clone of I (zero distance, created by
  //   cell weighting), return -1 so the caller skips this attempt
  // a clone has the same velocity as I so cannot collide with it, and the
  //   attempt count includes clone pairs, so as with random partner
  //   selection a clone pair must use up the attempt, which happens with
  //   probability (# of clones of I)/(np-1); clones are skipped below

  xj = particles[plist[j]].x;
  if (xi[0] == xj[0] && xi[1] == xj[1] && xi[2] == xj[2]) return -1;

  while (count < nlimit) {
    count++;

    // skip this J if I,J last collided with each other

    if (nn_last_partner[i] == j+1 && nn_last_partner[j] == i+1) {
      j++;
      if (j == np) j = 0;
      continue;
    }

    // rsq = squared distance between particles I and J
    // if rsq = 0.0, skip this J
    //   could be I = J, or a cloned J at same position as I
    // if rsq <= threshsq, this J is collision partner
    // if rsq = smallest yet seen, this J is tentative collision partner

    jpart = &particles[plist[j]];
    xj = jpart->x;
    dx = xi[0] - xj[0];
    dy = xi[1] - xj[1];
    dz = xi[2] - xj[2];
    rsq = dx*dx + dy*dy + dz*dz;

    if (rsq > 0.0) {
      if (rsq <= threshsq) {
        jneigh = j;
        break;
      }
      if (rsq < minrsq) {
        minrsq = rsq;
        jneigh = j;
      }
    }

    j++;
    if (j == np) j = 0;
  }

  return jneigh;
}

/* ----------------------------------------------------------------------
   for particle I, find collision partner J via near neighbor algorithm
   returns a J neighbor, even if not that near, or -1 to skip the
     attempt if the random starting J is a clone of I
   same near neighbor algorithm as in find_nn()
     looking for J particles in jlist of length Np = ngroup[jgroup]
     ilist = jlist when igroup = jgroup
   this version is for multi group collisions
------------------------------------------------------------------------- */

int Collide::find_nn_group(int i, int *ilist, int np, int *jlist, int *plist,
                           int *nn_igroup, int *nn_jgroup)
{
  int jneigh;
  double dx,dy,dz,rsq;
  double *xj;

  // if ilist = jlist and np = 2, just return J = non-I particle
  // np is never < 2 for ilist = jlist
  // np is never < 1 for ilist != jlist

  if (ilist == jlist && np == 2) return (i+1) % 2;

  Particle::OnePart *ipart,*jpart;
  Particle::OnePart *particles = particle->particles;
  double dt = update->dt;

  // thresh = distance particle I moves in this timestep

  ipart = &particles[plist[ilist[i]]];
  double *vi = ipart->v;
  double *xi = ipart->x;
  double threshsq =  dt*dt * (vi[0]*vi[0]+vi[1]*vi[1]+vi[2]*vi[2]);
  double minrsq = BIG;

  // nlimit = max # of J candidates to consider

  int nlimit = MIN(nearlimit,np-1);
  int count = 0;

  // pick a random starting J
  // jneigh = collision partner when exit loop
  //   set to initial J as default in case no Nlimit J meets criteria

  int j = np * random->uniform();
  if (ilist == jlist)
    while (i == j) j = np * random->uniform();
  jneigh = j;

  // if the random starting J is a clone of I, return -1 so the caller
  //   skips this attempt, see find_nn()

  xj = particles[plist[jlist[j]]].x;
  if (xi[0] == xj[0] && xi[1] == xj[1] && xi[2] == xj[2]) return -1;

  while (count < nlimit) {
    count++;

    // skip this J if I,J last collided with each other

    if (nn_igroup[i] == j+1 && nn_jgroup[j] == i+1) {
      j++;
      if (j == np) j = 0;
      continue;
    }

    // rsq = squared distance between particles I and J
    // if rsq = 0.0, skip this J
    //   could be I = J, or a cloned J at same position as I
    // if rsq <= threshsq, this J is collision partner
    // if rsq = smallest yet seen, this J is tentative collision partner

    jpart = &particles[plist[jlist[j]]];
    xj = jpart->x;
    dx = xi[0] - xj[0];
    dy = xi[1] - xj[1];
    dz = xi[2] - xj[2];
    rsq = dx*dx + dy*dy + dz*dz;

    if (rsq > 0.0) {
      if (rsq <= threshsq) {
        jneigh = j;
        break;
      }
      if (rsq < minrsq) {
        minrsq = rsq;
        jneigh = j;
      }
    }

    j++;
    if (j == np) j = 0;
  }

  return jneigh;
}

/* ----------------------------------------------------------------------
   reallocate a nn_last_partner vector to allow for N values
   increase size by multiples of 2x
------------------------------------------------------------------------- */

void Collide::realloc_nn(int n, int *&vec)
{
  while (n > max_nn) max_nn *= 2;
  memory->destroy(vec);
  memory->create(vec,max_nn,"collide:nn_last_partner");
}

/* ----------------------------------------------------------------------
   set nn_last_partner[N] = 0 for newly created particle
   grow the vector if necessary
------------------------------------------------------------------------- */

void Collide::set_nn(int n)
{
  if (n == max_nn) {
    max_nn *= 2;
    memory->grow(nn_last_partner,max_nn,"collide:nn_last_partner");
  }
  nn_last_partner[n] = 0;
}

/* ----------------------------------------------------------------------
   grow the group last partner vectors if necessary so index N is valid
   capacity is tracked separately from nn_last_partner via max_nn_group
------------------------------------------------------------------------- */

void Collide::set_nn_group(int n)
{
  if (n < max_nn_group) return;
  while (n >= max_nn_group) max_nn_group *= 2;
  memory->grow(nn_last_partner_igroup,max_nn_group,"collide:nn_last_partner");
  memory->grow(nn_last_partner_jgroup,max_nn_group,"collide:nn_last_partner");
}
