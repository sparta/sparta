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
#include "stdlib.h"
#include "string.h"
#include "fix_field_forcing_grid.h"
#include "update.h"
#include "domain.h"
#include "comm.h"
#include "grid.h"
#include "input.h"
#include "random_xoshiro.h"
#include "random_mars.h"
#include "math_const.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;
using namespace MathConst;

enum{NOFIELD,CFIELD,PFIELD,GFIELD};             // same as update.cpp

/* ---------------------------------------------------------------------- */

FixFieldForcingGrid::FixFieldForcingGrid(SPARTA *sparta, int narg, char **arg) :
  Fix(sparta, narg, arg)
{
  // 3d or 2d, but not axisymmetric, and fully periodic

  if (domain->axisymmetric)
    error->all(FLERR,"Fix field/forcing/grid cannot be used with "
               "axisymmetric simulation");

  int periodic[3];
  if (!domain->periodic(periodic))
    error->all(FLERR,"Fix field/forcing/grid requires fully periodic "
               "simulation box");

  dimension = domain->dimension;

  // parse args

  if (narg < 5) error->all(FLERR,"Illegal fix field/forcing/grid command");

  epsilon = input->numeric(FLERR,arg[2]);
  tau = input->numeric(FLERR,arg[3]);
  nkvec = input->inumeric(FLERR,arg[4]);

  if (epsilon < 0.0)
    error->all(FLERR,"Fix field/forcing/grid epsilon must be >= 0.0");
  if (tau <= 0.0) error->all(FLERR,"Fix field/forcing/grid tau must be > 0.0");
  if (nkvec <= 0) error->all(FLERR,"Illegal fix field/forcing/grid command");
  if (narg-5 != 3*nkvec)
    error->all(FLERR,"Illegal fix field/forcing/grid command");

  // wave vectors are integer mode numbers in units of 2 PI / box length
  // integer values ensure the field is periodic across the box

  memory->create(kvecs,nkvec,3,"field/forcing/grid:kvecs");

  int iarg = 5;
  for (int ik = 0; ik < nkvec; ik++) {
    kvecs[ik][0] = input->inumeric(FLERR,arg[iarg]);
    kvecs[ik][1] = input->inumeric(FLERR,arg[iarg+1]);
    kvecs[ik][2] = input->inumeric(FLERR,arg[iarg+2]);
    if (kvecs[ik][0] == 0.0 && kvecs[ik][1] == 0.0 && kvecs[ik][2] == 0.0)
      error->all(FLERR,"Fix field/forcing/grid wave vector cannot be (0,0,0)");
    if (dimension == 2 && kvecs[ik][2] != 0.0)
      error->all(FLERR,"Fix field/forcing/grid wave vector z component "
                 "must be 0 for 2d");
    iarg += 3;
  }

  // fix settings
  // array_grid always has 3 columns, z column is zero for 2d
  // only x,y field components act on particles for 2d

  per_grid_flag = 1;
  size_per_grid_cols = 3;
  per_grid_freq = 1;
  per_grid_field = 1;

  field_active[0] = field_active[1] = 1;
  field_active[2] = (dimension == 3) ? 1 : 0;

  // gridmigrate so that grid_changed() is invoked when grid cells change
  // array_grid is not migrated, instead it is re-evaluated immediately
  //   from the current Fourier coefficients for the new set of owned cells

  gridmigrate = 1;

  // Fourier coefficients and forcing clock are stored in restart files

  restart_global = 1;

  // random number generator, same on every proc
  // all procs draw from ranmaster to keep its streams in step,
  //   then use the seed from proc 0, so the field is guaranteed identical

  double seed = update->ranmaster->uniform();
  MPI_Bcast(&seed,1,MPI_DOUBLE,0,world);
  random = new RanXoshiro(seed);

  // Fourier coefficients, initially zero

  memory->create(fr,nkvec,3,"field/forcing/grid:fr");
  memory->create(fi,nkvec,3,"field/forcing/grid:fi");
  memory->create(prefacN_r,nkvec,3,"field/forcing/grid:prefacN_r");
  memory->create(prefacN_i,nkvec,3,"field/forcing/grid:prefacN_i");

  for (int ik = 0; ik < nkvec; ik++)
    for (int m = 0; m < 3; m++)
      fr[ik][m] = fi[ik][m] = prefacN_r[ik][m] = prefacN_i[ik][m] = 0.0;

  firstflag = 1;
  lasttime = 0.0;
  pending = 0.0;

  // per-grid memory initialization

  maxgrid = 0;
  array_grid = NULL;
}

/* ---------------------------------------------------------------------- */

FixFieldForcingGrid::~FixFieldForcingGrid()
{
  if (copymode) return;

  delete random;
  memory->destroy(kvecs);
  memory->destroy(fr);
  memory->destroy(fi);
  memory->destroy(prefacN_r);
  memory->destroy(prefacN_i);
  memory->destroy(array_grid);
}

/* ---------------------------------------------------------------------- */

int FixFieldForcingGrid::setmask()
{
  int mask = 0;
  mask |= POST_RUN;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixFieldForcingGrid::init()
{
  // if this fix provides the global field, it must be updated periodically

  if (update->fstyle == GFIELD && strcmp(update->fieldID,id) == 0) {
    if (update->fieldfreq == 0)
      error->all(FLERR,"Fix field/forcing/grid requires global field "
                 "with Nfreq > 0");
    double interval = update->fieldfreq*update->dt;
    if (interval >= 2.0*tau)
      error->all(FLERR,"Fix field/forcing/grid update interval "
                 "Nfreq*dt must be < 2*tau");
    if (interval > tau && comm->me == 0)
      error->warning(FLERR,"Fix field/forcing/grid update interval "
                     "Nfreq*dt is larger than tau");
  }

  // (re)start the forcing clock from the current simulation time
  // time elapsed in earlier runs since the last update was saved in pending
  //   by post_run(), so a jump of the simulation time between runs, e.g.
  //   via reset_timestep or the timestep command, is not counted

  lasttime = current_time();

  // allocate array_grid
  // before coefficients are first updated: field is zero
  // afterwards (later run, or coefficients restored from restart file):
  //   evaluate field from current coefficients, since grid cells may have
  //   changed and the field must be valid for a dump on the setup step and
  //   for the steps of this run before the next coefficient update

  if (grid->nlocal > maxgrid) grow_array_grid();
  if (firstflag) zero_array_grid();
  else evaluate_field();
}

/* ----------------------------------------------------------------------
   end of run: save time elapsed since last coefficient update in pending
   before the first update, nothing is saved, so the clock starts with
   the first run in which the coefficients are updated
------------------------------------------------------------------------- */

void FixFieldForcingGrid::post_run()
{
  double now = current_time();
  if (!firstflag) pending += now - lasttime;
  lasttime = now;
}

/* ----------------------------------------------------------------------
   per-processor list of grid cells changed (load balance or adaptation)
   array_grid is now indexed incorrectly and may be too small
   re-evaluate it now, so it is also valid for output on this step
     (e.g. fix balance on a stats step), not only for the next move
   the Fourier coefficients are not advanced
------------------------------------------------------------------------- */

void FixFieldForcingGrid::grid_changed()
{
  evaluate_field();
}

/* ----------------------------------------------------------------------
   called by Update every Nfreq steps
   advance forcing coefficients in time, then evaluate per-grid field
------------------------------------------------------------------------- */

void FixFieldForcingGrid::compute_field()
{
  advance_coeffs();
  evaluate_field();
}

/* ----------------------------------------------------------------------
   current simulation time, valid also when fix dt/reset changes timestep
   only differences within one run are used, since the simulation time is
     not kept consistent across runs by reset_timestep or timestep commands
------------------------------------------------------------------------- */

double FixFieldForcingGrid::current_time()
{
  return update->time +
    (update->ntimestep - update->time_last_update) * update->dt;
}

/* ----------------------------------------------------------------------
   advance Fourier coefficients of forcing over time since last update
   each component of f_r and f_i is an Ornstein-Uhlenbeck process:
     f(t+dt) = (1 - dt/tau) f(t) + sqrt(2 epsilon dt)/tau * N(0,1)
   prefacN_r,prefacN_i = solenoidal projection of f_r,f_i
     removes component of f parallel to k, so forcing is divergence free
     uses direction of physical wave vector 2 PI (nx/Lx, ny/Ly, nz/Lz),
       scaled by Lx/(2 PI) so a cubic box uses the mode numbers unchanged
   same random numbers on every proc, so coefficients are identical
------------------------------------------------------------------------- */

void FixFieldForcingGrid::advance_coeffs()
{
  double now = current_time();
  double dt = pending + (now - lasttime);
  lasttime = now;
  pending = 0.0;
  firstflag = 0;

  // no time elapsed (e.g. called twice on same step), keep current values

  if (dt <= 0.0) return;

  // explicit update is unstable for an interval >= 2 tau
  // dt is identical on all procs

  if (dt >= 2.0*tau)
    error->all(FLERR,"Fix field/forcing/grid update interval "
               "Nfreq*dt must be < 2*tau");

  double decay = 1.0 - dt/tau;
  double amp = sqrt(2.0*epsilon*dt)/tau;

  double *prd = domain->prd;
  double yscale = prd[0]/prd[1];
  double zscale = prd[0]/prd[2];

  for (int ik = 0; ik < nkvec; ik++) {
    double kx = kvecs[ik][0];
    double ky = kvecs[ik][1] * yscale;
    double kz = kvecs[ik][2] * zscale;
    double ksq = kx*kx + ky*ky + kz*kz;

    for (int m = 0; m < 3; m++) fr[ik][m] = decay*fr[ik][m] +
                                  amp*random->gaussian();
    for (int m = 0; m < 3; m++) fi[ik][m] = decay*fi[ik][m] +
                                  amp*random->gaussian();

    double frdotk = fr[ik][0]*kx + fr[ik][1]*ky + fr[ik][2]*kz;
    double fidotk = fi[ik][0]*kx + fi[ik][1]*ky + fi[ik][2]*kz;

    prefacN_r[ik][0] = fr[ik][0] - kx*frdotk/ksq;
    prefacN_r[ik][1] = fr[ik][1] - ky*frdotk/ksq;
    prefacN_r[ik][2] = fr[ik][2] - kz*frdotk/ksq;

    prefacN_i[ik][0] = fi[ik][0] - kx*fidotk/ksq;
    prefacN_i[ik][1] = fi[ik][1] - ky*fidotk/ksq;
    prefacN_i[ik][2] = fi[ik][2] - kz*fidotk/ksq;
  }
}

/* ----------------------------------------------------------------------
   reallocate array_grid to hold all owned grid cells
------------------------------------------------------------------------- */

void FixFieldForcingGrid::grow_array_grid()
{
  maxgrid = grid->maxlocal;
  memory->destroy(array_grid);
  memory->create(array_grid,maxgrid,3,"field/forcing/grid:array_grid");
}

/* ---------------------------------------------------------------------- */

void FixFieldForcingGrid::zero_array_grid()
{
  bigint nbytes = (bigint) grid->nlocal * 3;
  if (nbytes) memset(&array_grid[0][0],0,nbytes*sizeof(double));
}

/* ----------------------------------------------------------------------
   evaluate forcing field at center point of every owned grid cell
   field = sum over k of 2 Re[ (prefacN_r + i prefacN_i) exp(i k.x) ]
     with k.x evaluated in box-scaled coords, x in (-PI,PI) in each dim
------------------------------------------------------------------------- */

void FixFieldForcingGrid::evaluate_field()
{
  if (grid->nlocal > maxgrid) grow_array_grid();

  double *prd = domain->prd;
  double *boxlo = domain->boxlo;

  Grid::ChildCell *cells = grid->cells;
  int nglocal = grid->nlocal;

  double xc,yc,zc,kxc,kyc,kzc;
  double kdotx,c,s;

  for (int icell = 0; icell < nglocal; icell++) {

    // center point of grid cell

    xc = 0.5 * (cells[icell].lo[0] + cells[icell].hi[0]);
    yc = 0.5 * (cells[icell].lo[1] + cells[icell].hi[1]);
    zc = 0.5 * (cells[icell].lo[2] + cells[icell].hi[2]);

    // k xyz c = convert grid center pt to (-PI,PI) within each periodic dim

    kxc = (xc - boxlo[0]) / prd[0] * MY_2PI - MY_PI;
    kyc = (yc - boxlo[1]) / prd[1] * MY_2PI - MY_PI;
    kzc = (zc - boxlo[2]) / prd[2] * MY_2PI - MY_PI;

    // loop over wave vectors

    array_grid[icell][0] = 0.0;
    array_grid[icell][1] = 0.0;
    array_grid[icell][2] = 0.0;

    for (int ik = 0; ik < nkvec; ik++) {
      kdotx = kvecs[ik][0]*kxc + kvecs[ik][1]*kyc + kvecs[ik][2]*kzc;
      c = cos(kdotx);
      s = sin(kdotx);

      array_grid[icell][0] += 2.0 * (prefacN_r[ik][0]*c - prefacN_i[ik][0]*s);
      array_grid[icell][1] += 2.0 * (prefacN_r[ik][1]*c - prefacN_i[ik][1]*s);
      if (dimension == 3)
        array_grid[icell][2] += 2.0 * (prefacN_r[ik][2]*c - prefacN_i[ik][2]*s);
    }
  }
}

/* ----------------------------------------------------------------------
   write global state to restart file, proc 0 only
   wave vectors, Ornstein-Uhlenbeck state, projected coefficients,
     and simulation time elapsed since last coefficient update
   random number generator state is not stored, so a restarted run is
     statistically, not bitwise, equivalent to an uninterrupted one
------------------------------------------------------------------------- */

void FixFieldForcingGrid::write_restart(FILE *fp)
{
  if (comm->me) return;

  int ndouble = 15*nkvec + 1;
  int size = 2*sizeof(int) + ndouble*sizeof(double);

  double *buf = new double[ndouble];
  int m = 0;
  for (int ik = 0; ik < nkvec; ik++)
    for (int j = 0; j < 3; j++) {
      buf[m++] = kvecs[ik][j];
      buf[m++] = fr[ik][j];
      buf[m++] = fi[ik][j];
      buf[m++] = prefacN_r[ik][j];
      buf[m++] = prefacN_i[ik][j];
    }
  // during a run (periodic restart output), add time elapsed in this run
  // between runs, post_run() has already saved it in pending

  double elapsed = pending;
  if (update->runflag) elapsed += current_time() - lasttime;
  buf[m++] = firstflag ? 0.0 : elapsed;

  int flag = firstflag;
  fwrite(&size,sizeof(int),1,fp);
  fwrite(&nkvec,sizeof(int),1,fp);
  fwrite(&flag,sizeof(int),1,fp);
  fwrite(buf,sizeof(double),ndouble,fp);

  delete [] buf;
}

/* ----------------------------------------------------------------------
   restore global state from restart file buffer, on every proc
   buf may not be aligned for doubles, so copy values out with memcpy
------------------------------------------------------------------------- */

void FixFieldForcingGrid::restart(char *buf, int nbytes)
{
  // nbytes = size of the state in the restart file, must match write_restart()

  if (nbytes < (int) (2*sizeof(int)))
    error->all(FLERR,"Invalid fix field/forcing/grid state in restart file");

  int nkvec_restart,flag;
  memcpy(&nkvec_restart,buf,sizeof(int));
  buf += sizeof(int);
  memcpy(&flag,buf,sizeof(int));
  buf += sizeof(int);

  if (nkvec_restart != nkvec)
    error->all(FLERR,"Fix field/forcing/grid wave vectors do not match "
               "restart file");

  int ndouble = 15*nkvec + 1;
  if (nbytes != (int) (2*sizeof(int) + ndouble*sizeof(double)))
    error->all(FLERR,"Invalid fix field/forcing/grid state in restart file");

  double *dbuf = new double[ndouble];
  memcpy(dbuf,buf,ndouble*sizeof(double));

  int m = 0;
  for (int ik = 0; ik < nkvec; ik++)
    for (int j = 0; j < 3; j++) {
      if (dbuf[m++] != kvecs[ik][j]) {
        delete [] dbuf;
        error->all(FLERR,"Fix field/forcing/grid wave vectors do not match "
                   "restart file");
      }
      fr[ik][j] = dbuf[m++];
      fi[ik][j] = dbuf[m++];
      prefacN_r[ik][j] = dbuf[m++];
      prefacN_i[ik][j] = dbuf[m++];
    }
  pending = dbuf[m++];
  firstflag = flag;

  delete [] dbuf;
}

/* ---------------------------------------------------------------------- */

double FixFieldForcingGrid::memory_usage()
{
  double bytes = 0.0;
  bytes += (double) maxgrid * 3 * sizeof(double);
  bytes += (double) nkvec * 3 * 5 * sizeof(double);
  return bytes;
}
