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
#include "string.h"
#include "surf_collide.h"
#include "update.h"
#include "surf.h"
#include "surf_react.h"
#include "input.h"
#include "variable.h"
#include "memory.h"
#include "error.h"
#include "random_knuth.h"
#include "particle.h"
#include "collide.h"
#include "modify.h"
#include "fix.h"
#include "fix_ambipolar.h"
#include "math_extra.h"
#include "math_const.h"

using namespace SPARTA_NS;
using namespace MathConst;

enum{INT,DOUBLE};                        // several files
enum{NONE,DISCRETE,SMOOTH};              // several files
enum{NUMERIC,CUSTOM,VARIABLE,VAREQUAL,VARSURF};   // surf_collide classes

/* ---------------------------------------------------------------------- */

SurfCollide::SurfCollide(SPARTA *sparta, int, char **arg) :
  Pointers(sparta)
{
  // ID and style
  // ID must be all alphanumeric chars or underscores

  // check ID before allocating, so an error leaves nothing to free

  int n = strlen(arg[0]) + 1;
  for (int i = 0; i < n-1; i++)
    if (!isalnum(arg[0][i]) && arg[0][i] != '_')
      error->all(FLERR,"Surf_collide ID must be alphanumeric or "
                 "underscore characters");

  id = new char[n];
  strcpy(id,arg[0]);

  n = strlen(arg[1]) + 1;
  style = new char[n];
  strcpy(style,arg[1]);

  dynamicflag = 0;
  allowreact = 1;
  transparent = 0;
  mirror_flag = 0;

  index_vibmode = index_ionambi = index_velambi = -1;
  pool_especies = -1;
  vector_flag = 1;
  size_vector = 2;

  nsingle = ntotal = 0;
  tname = NULL;

  // defaults for styles that never call parse_tsurf()/check_tsurf()
  // persurf_wrapper() reads persurf_temperature for any style

  tmode = NUMERIC;
  tsurf = 0.0;
  tfreq = 1;
  tindex_var = tindex_custom = -1;
  persurf_temperature = 0;
  t_persurf = NULL;

  n_owned = n_localghost = 0;
  t_owned = t_localghost = NULL;

  kokkosable = copy = copymode = 0;

  random = NULL;
}

/* ---------------------------------------------------------------------- */

SurfCollide::~SurfCollide()
{
  if (copy) return;

  delete [] id;
  delete [] style;
  delete [] tname;

  delete random;

  memory->destroy(t_owned);
  memory->destroy(t_localghost);
}

/* ---------------------------------------------------------------------- */

void SurfCollide::init()
{
  nsingle = ntotal = 0;
  pool_init();
}

/* ---------------------------------------------------------------------- */

void SurfCollide::tally_reset()
{
  nsingle = 0;
}

/* ---------------------------------------------------------------------- */

void SurfCollide::tally_update()
{
  ntotal += nsingle;
}

/* ----------------------------------------------------------------------
   return 1 if Tsurf is a per-surf value, i.e. a surf-style variable
     or a custom per-surf attribute, else 0
   valid before init(): checks the current style of a Tsurf variable,
     which may have been redefined since check_tsurf() last set tmode
------------------------------------------------------------------------- */

int SurfCollide::persurf_tsurf()
{
  if (tmode == VAREQUAL || tmode == VARSURF) {
    int ivar = input->variable->find(tname);
    if (ivar >= 0 && input->variable->surf_style(ivar)) return 1;
    return 0;
  }
  if (tmode == CUSTOM) return 1;
  return 0;
}

/* ----------------------------------------------------------------------
   wrapper() variant that first resolves this instance's per-surf
   temperature for local surf index isurf (VARSURF/CUSTOM modes), mirroring
   the per-surf lookup each style's collide() performs. Then invokes the
   style's wrapper() with NULL coeffs so it reflects using the just-set
   tsurf. Called by SurfReactAdsorb for PS reaction products whose scatter
   model is NOMODEL ('none'): without this the wrapper reuses a stale tsurf
   (whatever face collided last), emitting products at the wrong temperature.
------------------------------------------------------------------------- */

void SurfCollide::persurf_wrapper(Particle::OnePart *p, double *norm,
                                  int isurf)
{
  if (persurf_temperature) {
    tsurf = t_persurf[isurf];
    if (tsurf <= 0.0) error->one(FLERR,"Surf_collide tsurf <= 0.0");
  }

  wrapper(p,norm,NULL,NULL);
}

/* ---------------------------------------------------------------------- */

void SurfCollide::parse_tsurf(char *str)
{
  tname = NULL;
  tfreq = 1;

  if (strstr(str,"v_") == str) {
    tmode = VARIABLE;
    dynamicflag = 1;
    int n = strlen(&str[2]) + 1;
    tname = new char[n];
    strcpy(tname,&str[2]);
  } else if (strstr(str,"s_") == str) {
    tmode = CUSTOM;
    dynamicflag = 1;
    int n = strlen(&str[2]) + 1;
    tname = new char[n];
    strcpy(tname,&str[2]);
  } else {
    tmode = NUMERIC;
    tsurf = input->numeric(FLERR,str);
    if (tsurf <= 0.0) error->all(FLERR,"Surf_collide tsurf <= 0.0");
  }

  // error checks

  if (tmode == VARIABLE) {
    tindex_var = input->variable->find(tname);
    if (tindex_var < 0)
      error->all(FLERR,"Surf_collide tsurf variable name does not exist");
    if (input->variable->equal_style(tindex_var)) tmode = VAREQUAL;
    else if (input->variable->surf_style(tindex_var)) tmode = VARSURF;
    else error->all(FLERR,"Surf_collide tsurf variable is invalid style");

  } else if (tmode == CUSTOM) {
    tindex_custom = surf->find_custom(tname);
    if (tindex_custom < 0)
      error->all(FLERR,"Surf_collide tsurf could not find custom attribute");
    if (surf->etype[tindex_custom] != DOUBLE)
      error->all(FLERR,"Surf_collide tsurf custom attribute is not a float");
    if (surf->esize[tindex_custom] > 0)
      error->all(FLERR,"Surf_collide tsurf custom attribute is not a vector");
  }
}

/* ---------------------------------------------------------------------- */

void SurfCollide::check_tsurf()
{
  if (tmode == VAREQUAL || tmode == VARSURF) {
    tindex_var = input->variable->find(tname);
    if (tindex_var < 0)
      error->all(FLERR,"Surf_collide tsurf variable name does not exist");

    // the variable may have been deleted and redefined with another style
    //   since the previous run, so set tmode from its current style

    if (input->variable->equal_style(tindex_var)) tmode = VAREQUAL;
    else if (input->variable->surf_style(tindex_var)) tmode = VARSURF;
    else error->all(FLERR,"Surf_collide tsurf variable is invalid style");
  } else if (tmode == CUSTOM) {
    tindex_custom = surf->find_custom(tname);
    if (tindex_custom < 0)
      error->all(FLERR,"Surf_collide tsurf could not find custom attribute");
    if (surf->etype[tindex_custom] != DOUBLE)
      error->all(FLERR,"Surf_collide tsurf custom attribute is not a float");
    if (surf->esize[tindex_custom] > 0)
      error->all(FLERR,"Surf_collide tsurf custom attribute is not a vector");
  }

  persurf_temperature = 0;
  if (tmode == VARSURF || tmode == CUSTOM) persurf_temperature = 1;
}

/* ----------------------------------------------------------------------
   recalculate Tsurf values which are dynamic
   called by Update::setup() and Update::run()
---------------------------------------------------------------------- */

void SurfCollide::dynamic()
{
  // VAREQUAL mode
  // equal-style variable sets single tsurf value for all surfs

  if (tmode == VAREQUAL) {

    // only evaluate variable if timestep is multiple of tfreq
    // also evaluate at first step of a run so tsurf is always set

    if (update->ntimestep % tfreq &&
        update->ntimestep != update->firststep) return;
    tsurf = input->variable->compute_equal(tindex_var);
    if (tsurf <= 0.0) error->all(FLERR,"Surf_collide tsurf <= 0.0");

  // VARSURF mode
  // surf-style variable sets new tsurf values for all surfs
  // particle/surf collisions access t_persurf for local+ghost values

  } else if (tmode == VARSURF) {

    // only evaluate variable if timestep is multiple of tfreq

    // also evaluate at first step of a run (same on all procs),
    //   so t_owned/t_persurf are always allocated and set

    int spreadflag = 0;
    if (update->ntimestep % tfreq == 0 ||
        update->ntimestep == update->firststep) {
      if (n_owned != surf->nown) {
        memory->destroy(t_owned);
        n_owned = surf->nown;
        memory->create(t_owned,n_owned,"surfcollide:t_owned");
      }

      input->variable->compute_surf(tindex_var,t_owned,1,0);
      spreadflag = 1;
    }

    // spread t_owned values to t_localghost values via spread_own2local()
    // if just re-computed variable OR surfs are
    //   distributed and load balance/adaptation took place on previous step

    if (spreadflag ||
        (surf->distributed && surf->localghost_changed_step == update->ntimestep-1)) {
      if (n_localghost != surf->nlocal + surf->nghost) {
        memory->destroy(t_localghost);
        n_localghost = surf->nlocal + surf->nghost;
        memory->create(t_localghost,n_localghost,"surfcollide:t_localghost");
      }

      surf->spread_own2local(1,DOUBLE,t_owned,t_localghost);
      t_persurf = t_localghost;
    }

  // CUSTOM mode
  // ensure access to custom per-surf vec for tsurf values for all surfs
  // particle/surf collisions access t_persurf for local+ghost values

  } else if (tmode == CUSTOM) {

    // spread owned values to local+ghost values via spread_custom()
    // estatus == 1 means owned values already spread to local+ghost values
    // if estatus == 0: owned values are new OR
    //   surfs are distributed and load balance/adaptation took place

    if (surf->estatus[tindex_custom] == 0) surf->spread_custom(tindex_custom);

    // edvec_local is indexed by the per-type slot ewhich[tindex_custom],
    //  not by the global custom index tindex_custom (see Surf::add_custom)

    t_persurf = surf->edvec_local[surf->ewhich[tindex_custom]];
  }
}

/* ---------------------------------------------------------------------- */

double SurfCollide::compute_vector(int i)
{
  one[0] = nsingle;
  one[1] = ntotal;
  MPI_Allreduce(one,all,2,MPI_DOUBLE,MPI_SUM,world);

  return all[i];
}

/* ----------------------------------------------------------------------
   update per-particle custom attributes (fix vibmode, fix ambipolar) of
     particle P, product k (0 = ip, 1 = jp) of a collision, at wall
     temperature temp, tvib for the vibrational modes (< 0 = levels set)
   if a reaction reset the products' velocities (velreset), its collision
     model set their state: use that model's temperatures
   temp <= 0: no temperature to set them at, leave them as they are
------------------------------------------------------------------------- */

void SurfCollide::custom_update(Particle::OnePart *p, int k, double temp,
                                double tvib, const double *vstream,
                                int velreset, int isr, int reaction)
{
  if (velreset) surf->sr[isr]->product_temp(reaction,k,p->ispecies,temp,tvib);
  if (temp <= 0.0) return;
  int i = p - particle->particles;
  modify->update_custom(i,temp,temp,tvib,(double *) vstream);
}

/* ----------------------------------------------------------------------
   look up the per-particle attributes the product energy pool sets
   called by init(), fixes are already constructed
------------------------------------------------------------------------- */

void SurfCollide::pool_init()
{
  index_vibmode = particle->find_custom((char *) "vibmode");

  pool_especies = -1;
  for (int ifix = 0; ifix < modify->nfix; ifix++)
    if (strcmp(modify->fix[ifix]->style,"ambipolar") == 0 ||
        strcmp(modify->fix[ifix]->style,"ambipolar/kk") == 0)
      pool_especies = ((FixAmbipolar *) modify->fix[ifix])->especies;

  index_ionambi = index_velambi = -1;
  if (pool_especies >= 0) {
    index_ionambi = particle->find_custom((char *) "ionambi");
    index_velambi = particle->find_custom((char *) "velambi");
  }
}

/* ----------------------------------------------------------------------
   energy of particle P (index i) in the frame moving with velocity vframe
     (NULL = wall at rest): translational + rotational + vibrational,
     + translational energy of its electron if P is an ambipolar ion
------------------------------------------------------------------------- */

double SurfCollide::pool_energy(Particle::OnePart *p, int i,
                                const double *vframe)
{
  double vrel[3];
  for (int k = 0; k < 3; k++) vrel[k] = p->v[k] - (vframe ? vframe[k] : 0.0);
  double e = 0.5 * particle->species[p->ispecies].mass *
    MathExtra::lensq3(vrel) + p->erot + p->evib;

  if (index_ionambi >= 0 && particle->eivec[particle->ewhich[index_ionambi]][i]) {
    double *ve = particle->edarray[particle->ewhich[index_velambi]][i];
    for (int k = 0; k < 3; k++) vrel[k] = ve[k] - (vframe ? vframe[k] : 0.0);
    e += 0.5 * particle->species[pool_especies].mass * MathExtra::lensq3(vrel);
  }

  return e;
}

/* ----------------------------------------------------------------------
   return 1 if a surface reaction of a particle of species isp_in changed
     a species: IP's, or a product JP of another species
   a clone of the incoming particle (surf_react global create) adds mass,
     so there is no energy to conserve, its products keep their state
------------------------------------------------------------------------- */

int SurfCollide::pool_needed(Particle::OnePart *ip, Particle::OnePart *jp,
                             int isp_in)
{
  if (!ip) return 0;
  if (ip->ispecies != isp_in) return 1;
  if (jp && jp->ispecies != isp_in) return 1;
  return 0;
}

/* ----------------------------------------------------------------------
   share energy E over the products IP and JP (JP may be NULL) of a
     surface reaction on a wall that exchanges no energy with the gas
   serial Larsen-Borgnakke split at fixed total energy, as for the
     products of a gas-phase reaction:
     - each particle leaving the wall: translation with 2 kT mean energy
       (shape 2), rotation (shape rotdof/2), continuous vibration
       (shape vibdof/2), discrete vibrational levels per mode
     - an ambipolar ion's electron: translation (shape 2)
   discrete levels are sampled first, weighted by the density of states
     of the continuous modes, then the continuous modes in turn
   directions: dir = unit vector shared by IP and JP (specular, piston),
     NULL = each particle and electron cosine-law about norm (adiabatic);
     an electron always gets a cosine-law direction
   velocities are relative to the frame vframe (NULL = wall at rest)
------------------------------------------------------------------------- */

void SurfCollide::pool_reshare(double e, Particle::OnePart *ip,
                               Particle::OnePart *jp, const double *norm,
                               const double *dir, const double *vframe,
                               RanKnuth *rng)
{
  const double AdjustFactor = 0.99999999;
  double boltz = update->boltz;
  Particle::Species *species = particle->species;
  Particle::OnePart *particles = particle->particles;

  int rotflag = 0, vibstyle = NONE;
  if (Pointers::collide) {
    rotflag = (Pointers::collide->rotstyle != NONE);
    vibstyle = Pointers::collide->vibstyle;
  }

  // products: particles 0,1 and the electrons of ambipolar ions

  Particle::OnePart *plist[2] = {ip,jp};
  int np = jp ? 2 : 1;

  int eflag[2] = {0,0};
  if (index_ionambi >= 0) {
    int *ionambi = particle->eivec[particle->ewhich[index_ionambi]];
    for (int k = 0; k < np; k++)
      eflag[k] = ionambi[plist[k] - particles];
  }

  // shapes of the continuous modes
  // ckind,cpart,cshape = kind, product, shape of each continuous mode,
  //   in sampling order

  enum{TRANS,ROT,VIB,ELEC};
  int ckind[8],cpart[8];
  double cshape[8];
  int nc = 0;
  double stotal = 0.0;

  for (int k = 0; k < np; k++) {
    int isp = plist[k]->ispecies;
    if (rotflag && species[isp].rotdof > 0) {
      ckind[nc] = ROT; cpart[nc] = k; cshape[nc] = 0.5*species[isp].rotdof;
      stotal += cshape[nc++];
    }
    if (vibstyle == SMOOTH && species[isp].vibdof >= 2) {
      ckind[nc] = VIB; cpart[nc] = k; cshape[nc] = 0.5*species[isp].vibdof;
      stotal += cshape[nc++];
    }
    if (eflag[k]) {
      ckind[nc] = ELEC; cpart[nc] = k; cshape[nc] = 2.0;
      stotal += cshape[nc++];
    }
    ckind[nc] = TRANS; cpart[nc] = k; cshape[nc] = 2.0;
    stotal += cshape[nc++];
  }

  // discrete vibrational levels, each weighted by (1 - level energy / E)
  //   to the power stotal-1, the density of states of the continuous modes

  for (int k = 0; k < np; k++) {
    Particle::OnePart *p = plist[k];
    int isp = p->ispecies;
    p->erot = 0.0;
    p->evib = 0.0;
    if (vibstyle != DISCRETE || species[isp].vibdof < 2) continue;

    int nmode = species[isp].vibdof == 2 ? 1 : species[isp].nvibmode;
    int *levels = NULL;
    if (index_vibmode >= 0)
      levels = particle->eiarray[particle->ewhich[index_vibmode]][p - particles];

    for (int imode = 0; imode < nmode; imode++) {
      double quantum = boltz * species[isp].vibtemp[imode];
      int maxlevel = static_cast<int> (e / quantum);
      if (maxlevel == 0) {
        if (levels) levels[imode] = 0;
        continue;
      }
      int level;
      double elevel;
      do {
        level = static_cast<int> (rng->uniform() * (maxlevel+AdjustFactor));
        elevel = level * quantum;
      } while (elevel > e || pow(1.0 - elevel/e,stotal-1.0) < rng->uniform());
      if (levels) levels[imode] = level;
      p->evib += elevel;
      e -= elevel;
    }
  }

  // continuous modes: Beta-distributed fraction of the remaining energy
  //   for each mode but the last, which takes the rest

  double ec[8];
  for (int m = 0; m < nc; m++) {
    if (m == nc-1) ec[m] = e;
    else {
      ec[m] = e * pool_beta(rng,cshape[m],stotal-cshape[m]);
      e -= ec[m];
      stotal -= cshape[m];
    }
  }

  // set energies and velocities

  for (int m = 0; m < nc; m++) {
    Particle::OnePart *p = plist[cpart[m]];
    if (ckind[m] == ROT) p->erot = ec[m];
    else if (ckind[m] == VIB) p->evib = ec[m];
    else if (ckind[m] == TRANS) {
      double speed = sqrt(2.0*ec[m] / species[p->ispecies].mass);
      if (dir) for (int k = 0; k < 3; k++) p->v[k] = speed*dir[k];
      else pool_cosine(p->v,speed,norm,rng);
      if (vframe) for (int k = 0; k < 3; k++) p->v[k] += vframe[k];
    } else {
      double *ve = particle->edarray[particle->ewhich[index_velambi]]
        [p - particles];
      double speed = sqrt(2.0*ec[m] / species[pool_especies].mass);
      pool_cosine(ve,speed,norm,rng);
      if (vframe) for (int k = 0; k < 3; k++) ve[k] += vframe[k];
    }
  }
}

/* ----------------------------------------------------------------------
   v = velocity of magnitude speed, cosine-law direction about norm
------------------------------------------------------------------------- */

void SurfCollide::pool_cosine(double *v, double speed, const double *norm,
                              RanKnuth *rng)
{
  double t1[3],t2[3],a[3] = {0.0,0.0,0.0};
  int imin = 0;
  if (fabs(norm[1]) < fabs(norm[imin])) imin = 1;
  if (fabs(norm[2]) < fabs(norm[imin])) imin = 2;
  a[imin] = 1.0;
  MathExtra::cross3(norm,a,t1);
  MathExtra::norm3(t1);
  MathExtra::cross3(norm,t1,t2);

  double f = rng->uniform();
  double theta = MY_2PI * rng->uniform();
  double vperp = speed * sqrt(1.0 - f);
  double vtan = speed * sqrt(f);
  for (int k = 0; k < 3; k++)
    v[k] = vperp*norm[k] + vtan*(cos(theta)*t1[k] + sin(theta)*t2[k]);
}

/* ----------------------------------------------------------------------
   sample x from the Beta(a,b) distribution, a,b >= 1
------------------------------------------------------------------------- */

double SurfCollide::pool_beta(RanKnuth *rng, double a, double b)
{
  if (a == 1.0 && b == 1.0) return rng->uniform();
  if (a == 1.0) return 1.0 - pow(rng->uniform(),1.0/b);
  if (b == 1.0) return pow(rng->uniform(),1.0/a);

  // rejection against the maximum of the density at the mode

  double xm = (a-1.0) / (a+b-2.0);
  double x,y;
  do {
    x = rng->uniform();
    y = pow(x/xm,a-1.0) * pow((1.0-x)/(1.0-xm),b-1.0);
  } while (y < rng->uniform());
  return x;
}
