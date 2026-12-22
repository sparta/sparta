/* -*- c++ -*- ----------------------------------------------------------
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

#ifdef FIX_CLASS

FixStyle(adapt/macro,FixAdaptMacro)

#else

#ifndef SPARTA_FIX_ADAPT_MACRO_H
#define SPARTA_FIX_ADAPT_MACRO_H

#include "fix.h"

namespace SPARTA_NS {

class FixAdaptMacro : public Fix {
 public:
  FixAdaptMacro(class SPARTA *, int, char **);
  ~FixAdaptMacro();
  int setmask();
  void init();
  void setup();
  void end_of_step();
  double compute_scalar();
  double compute_vector(int);

 private:
  int last_adapt;
  bigint nrefine,ncoarsen,ncell;

  class AdaptMacro *adapt;
};

}

#endif
#endif

/* ERROR/WARNING messages:

E: Illegal ... command

Self-explanatory.  Check the input script syntax and compare to the
documentation for the command.  You can use -echo screen as a
command-line option when running SPARTA to see the offending line.

E: Fix adapt/macro filename must contain '*' character

This is so that a new macro grid file is written each time the
macro grid changes.

E: Fix adapt/macro must come after fix ave/grid ID

The fix ave/grid values must be computed before the macro grid is
adapted on the same timestep.

E: Cannot use fix adapt/macro when grid is not defined

Self-explanatory.

*/
