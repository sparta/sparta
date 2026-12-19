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

#include "stdlib.h"
#include "string.h"
#include "ctype.h"
#include "compute.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;

#define DELTA 4

/* ---------------------------------------------------------------------- */

Compute::Compute(SPARTA *sparta, int narg, char **arg) : Pointers(sparta)
{
  if (narg < 2) error->all(FLERR,"Illegal compute command");

  // compute ID and style
  // ID must be all alphanumeric chars or underscores

  // check ID before allocating, so an error leaves nothing to free

  int n = strlen(arg[0]) + 1;
  for (int i = 0; i < n-1; i++)
    if (!isalnum(arg[0][i]) && arg[0][i] != '_')
      error->all(FLERR,
                 "Compute ID must be alphanumeric or underscore characters");

  id = new char[n];
  strcpy(id,arg[0]);

  n = strlen(arg[1]) + 1;
  style = new char[n];
  strcpy(style,arg[1]);

  // set child class defaults

  scalar_flag = vector_flag = array_flag = 0;
  per_particle_flag = per_grid_flag = per_surf_flag = 0;
  post_process_grid_flag = post_process_isurf_grid_flag = 0;
  tally_groupbit = 0;
  gas_tally_flag = surf_tally_flag = boundary_tally_flag = 0;
  per_tally_flag = 0;

  timeflag = 0;
  ntime = maxtime = 0;
  tlist = NULL;

  first_init = 0;
  invoked_scalar = invoked_vector = invoked_array = -1;
  invoked_per_particle = invoked_per_grid = invoked_per_surf = -1;
  invoked_per_tally = 0;
  invoked_flag = 0;

  kokkos_flag = 0;
  copy = copymode = 0;

  // per-particle/grid/surf output pointers must start NULL.  A subclass only
  //   assigns the ones it uses, and usually only on its first invocation, so a
  //   compute that is defined but never consumed would otherwise carry garbage
  //   here and free() it at teardown.  ComputeKEParticleKokkos's destructor
  //   does exactly that, which corrupts the heap and surfaces much later as an
  //   abort inside MPI_Finalize.

  vector_particle = NULL;
  array_particle = NULL;
  vector_grid = NULL;
  array_grid = NULL;
  vector_surf = NULL;
  array_surf = NULL;
  vector_surf_tally = NULL;
  array_surf_tally = NULL;
}

/* ---------------------------------------------------------------------- */

Compute::~Compute()
{
  if (copy || copymode) return;

  delete [] id;
  delete [] style;
  memory->destroy(tlist);
}

/* ----------------------------------------------------------------------
   set first_init = 1
   called by Modify::init()
   used by Variable to check if computes can be invoked
------------------------------------------------------------------------- */

void Compute::set_init()
{
  first_init = 1;
}

/* ----------------------------------------------------------------------
   default for computes which post-process only their owned grid cells
   computes with post_process_grid_flag set override this
------------------------------------------------------------------------- */

void Compute::post_process_grid_rows(int, int, int, double **, int *,
                                     double *, int, double *, double *)
{
  error->all(FLERR,"Compute cannot post-process tallies of rows other "
             "than grid cells");
}

/* ----------------------------------------------------------------------
   add ntimestep to list of timesteps the compute will be called on
   do not add if already in list
   search from top downward, since list of times is in decreasing order
------------------------------------------------------------------------- */

void Compute::addstep(bigint ntimestep)
{
  // i = location in list to insert ntimestep

  int i;
  for (i = ntime-1; i >= 0; i--) {
    if (ntimestep == tlist[i]) return;
    if (ntimestep < tlist[i]) break;
  }
  i++;

  // extend list as needed

  if (ntime == maxtime) {
    maxtime += DELTA;
    memory->grow(tlist,maxtime,"compute:tlist");
  }

  // move remainder of list upward and insert ntimestep

  for (int j = ntime-1; j >= i; j--) tlist[j+1] = tlist[j];
  tlist[i] = ntimestep;
  ntime++;
}

/* ----------------------------------------------------------------------
   return 1/0 if ntimestep is or is not in list of calling timesteps
   if value(s) on top of list are less than ntimestep, delete them
   search from top downward, since list of times is in decreasing order
------------------------------------------------------------------------- */

int Compute::matchstep(bigint ntimestep)
{
  for (int i = ntime-1; i >= 0; i--) {
    if (ntimestep < tlist[i]) return 0;
    if (ntimestep == tlist[i]) return 1;
    if (ntimestep > tlist[i]) ntime--;
  }
  return 0;
}

/* ----------------------------------------------------------------------
   clean out list of timesteps to call the compute on
------------------------------------------------------------------------- */

void Compute::clearstep()
{
  ntime = 0;
}

/* ---------------------------------------------------------------------- */

bigint Compute::memory_usage()
{
  bigint bytes = 0;
  return bytes;
}
