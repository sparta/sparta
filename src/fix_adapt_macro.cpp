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
#include "fix_adapt_macro.h"
#include "adapt_macro.h"
#include "grid_macro.h"
#include "grid.h"
#include "fix_ave_grid.h"
#include "update.h"
#include "modify.h"
#include "comm.h"
#include "input.h"
#include "error.h"
#include "sparta_masks.h"

using namespace SPARTA_NS;

/* ---------------------------------------------------------------------- */

FixAdaptMacro::FixAdaptMacro(SPARTA *sparta, int narg, char **arg) :
  Fix(sparta, narg, arg)
{
  if (narg < 6) error->all(FLERR,"Illegal fix adapt/macro command");
  if (!grid->exist)
    error->all(FLERR,"Cannot use fix adapt/macro when grid is not defined");

  scalar_flag = 1;
  vector_flag = 1;
  size_vector = 3;
  global_freq = 1;

  // create instance of AdaptMacro class

  adapt = new AdaptMacro(sparta);
  adapt->mode = 1;

  // parse and check arguments using AdaptMacro class

  nevery = input->inumeric(FLERR,arg[2]);
  if (nevery <= 0) error->all(FLERR,"Illegal fix adapt/macro command");

  adapt->process_args(narg-3,&arg[3]);
  adapt->check_args(nevery);

  if (adapt->file && strchr(adapt->file,'*') == NULL)
    error->all(FLERR,"Fix adapt/macro filename must contain '*' character");

  last_adapt = 0;
  nrefine = ncoarsen = 0;
  ncell = 0;

  // create the macro grid now, so grid cells refined by fix adapt
  //   stay in their macro cell also before the first adaptation

  MacroGrid macro(sparta);
  macro.create_storage();

  // no particle data is modified
  // init() sets datamask_read, since the computes used may change

  datamask_modify = EMPTY_MASK;
}

/* ---------------------------------------------------------------------- */

FixAdaptMacro::~FixAdaptMacro()
{
  delete adapt;
}

/* ---------------------------------------------------------------------- */

int FixAdaptMacro::setmask()
{
  int mask = 0;
  mask |= END_OF_STEP;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixAdaptMacro::init()
{
  // re-check args in case computes or fixes changed

  adapt->check_args(nevery);

  // with KOKKOS, computes without KOKKOS support invoked by AdaptMacro
  //   read the particles on the host, else no particle data is needed there

  datamask_read = adapt->uses_host_compute() ? ALL_MASK : EMPTY_MASK;

  // insure each fix ave/grid whose values are used comes before this fix
  //   so that its tallies are up-to-date on timesteps adaptation occurs

  int fixme = modify->find_fix(id);
  for (int i = fixme+1; i < modify->nfix; i++) {
    Fix *f = modify->fix[i];
    if (dynamic_cast<FixAveGrid *>(f) && adapt->uses_fix(f->id)) {
      char str[128];
      snprintf(str,128,"Fix adapt/macro must come after fix ave/grid %s",
               f->id);
      error->all(FLERR,str);
    }
  }

  // add next adaptation step to all computes that store invocation times
  // since AdaptMacro may invoke its computes

  bigint nvalid = (update->ntimestep/nevery)*nevery + nevery;
  modify->addstep_compute_all(nvalid);
}

/* ----------------------------------------------------------------------
   count macro cells for output before the first adaptation
   the grid may have changed since the macro grid was last adapted,
     so reset macro cells which do not tile before counting
------------------------------------------------------------------------- */

void FixAdaptMacro::setup()
{
  ncell = adapt->ncells(1);
}

/* ----------------------------------------------------------------------
   adapt macro grid via AdaptMacro class
------------------------------------------------------------------------- */

void FixAdaptMacro::end_of_step()
{
  // wrap adaptivity with clearstep/addstep since it may invoke computes

  modify->clearstep_compute();

  // a skipped adaptation did not reset macro cells which do not tile

  adapt->adapt(nrefine,ncoarsen);
  ncell = adapt->ncells(adapt->skipped);

  last_adapt = (nrefine || ncoarsen) ? 1 : 0;
  if (last_adapt && adapt->file) adapt->write_file();

  modify->addstep_compute_all(update->ntimestep + nevery);
}

/* ----------------------------------------------------------------------
   return 0/1 for whether last adaptation changed the macro grid
------------------------------------------------------------------------- */

double FixAdaptMacro::compute_scalar()
{
  return (double) last_adapt;
}

/* ----------------------------------------------------------------------
   return stats for last adaptation and # of macro cells
------------------------------------------------------------------------- */

double FixAdaptMacro::compute_vector(int i)
{
  if (i == 0) return (double) nrefine;
  if (i == 1) return (double) ncoarsen;
  return (double) ncell;
}
