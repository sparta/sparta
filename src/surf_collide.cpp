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
#include "ctype.h"
#include "string.h"
#include "surf_collide.h"
#include "update.h"
#include "surf.h"
#include "input.h"
#include "variable.h"
#include "memory.h"
#include "error.h"
#include "random_knuth.h"

using namespace SPARTA_NS;

enum{INT,DOUBLE};                        // several files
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
