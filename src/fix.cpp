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

#include "string.h"
#include "ctype.h"
#include "fix.h"
#include "comm.h"
#include "memory.h"
#include "error.h"
#include "sparta_masks.h"

using namespace SPARTA_NS;

#define DELTA 4

/* ---------------------------------------------------------------------- */

Fix::Fix(SPARTA *sparta, int, char **arg) : Pointers(sparta)
{
  // fix ID and style
  // ID must be all alphanumeric chars or underscores

  // check ID before allocating, so an error leaves nothing to free

  int n = strlen(arg[0]) + 1;
  for (int i = 0; i < n-1; i++)
    if (!isalnum(arg[0][i]) && arg[0][i] != '_')
      error->all(FLERR,"Fix ID must be alphanumeric or underscore characters");

  id = new char[n];
  strcpy(id,arg[0]);

  n = strlen(arg[1]) + 1;
  style = new char[n];
  strcpy(style,arg[1]);

  // set child class defaults

  time_depend = 0;
  gridmigrate = 0;
  restart_global = 0;
  flag_update_custom = flag_gas_react = flag_surf_react = 0;
  flag_custom_surf_changed = 0;

  scalar_flag = vector_flag = array_flag = 0;
  per_particle_flag = per_grid_flag = per_surf_flag = 0;
  per_particle_field = per_grid_field = 0;

  // mask settings - same as in modify.cpp

  START_OF_STEP = 1;
  END_OF_STEP = 2;
  POST_RUN = 4;

  kokkos_flag = 0;
  copy = copymode = 0;

  execution_space = Host;
  datamask_read = ALL_MASK;
  datamask_modify = ALL_MASK;
}

/* ---------------------------------------------------------------------- */

Fix::~Fix()
{
  if (copy || copymode) return;

  delete [] id;
  delete [] style;
}

/* ----------------------------------------------------------------------
   default global restart state = none, written as a zero byte count
   so the restart file stays readable for a fix that sets restart_global
     without overriding this method
------------------------------------------------------------------------- */

void Fix::write_restart(FILE *fp)
{
  if (comm->me) return;
  int n = 0;
  fwrite(&n,sizeof(int),1,fp);
}
