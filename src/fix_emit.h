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

#ifndef SPARTA_FIX_EMIT_H
#define SPARTA_FIX_EMIT_H

#include "fix.h"

namespace SPARTA_NS {

class FixEmit : public Fix {
 public:
  FixEmit(class SPARTA *, int, char **);
  virtual ~FixEmit();
  int setmask();
  virtual void init();
  void start_of_step();
  double compute_vector(int);

  virtual void grid_changed();

 protected:
  int perspecies;
  class Region *region;
  char *idregion;           // region ID, region is re-resolved in init()
  class RanXoshiro *random;
  int nsingle;              // # of insertions in current step
  bigint ntotal;            // cumulative insertions across all steps,
                            //   bigint since it can exceed 2^31

  int ntask;           // # of insert tasks in underlying child class

  int active_current;  // set to 0 if grid cell data struct changes
                       // triggers rebuild of active cell list in child classes

  virtual void create_task(int) = 0;
  virtual void perform_task() = 0;

  virtual void create_tasks();
  double mol_inflow(double, double, double);
  int subsonic_temperature_check(int, double);
  void options(int, char **);
  virtual int option(int, char **);
};

}

#endif

/* ERROR/WARNING messages:

*/
