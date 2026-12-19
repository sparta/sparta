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

#ifdef COMMAND_CLASS

CommandStyle(adapt_macro,AdaptMacro)

#else

#ifndef SPARTA_ADAPT_MACRO_H
#define SPARTA_ADAPT_MACRO_H

#include "pointers.h"
#include "grid_macro.h"

namespace SPARTA_NS {

class AdaptMacro : protected Pointers {
 public:
  int mode;                 // 0 = adapt_macro command, 1 = fix adapt/macro
  int action1,action2;      // adaptation actions, so FixAdaptMacro can access
  char *file;               // output file name, so FixAdaptMacro can access
  int skipped;              // 1 if adapt() skipped the adaptation

  AdaptMacro(class SPARTA *);
  ~AdaptMacro();
  void command(int, char **);
  void process_args(int, char **);
  void check_args(int);
  void adapt(bigint &, bigint &);
  bigint ncells(int);
  int uses_fix(const char *);
  void write_file();

 private:
  int me,nprocs;
  int groupbit,style,niterate,regstyle;
  int rdecide,cdecide,combine,minlevel,maxlevel;
  double rvalue,cvalue;
  char *idregion;
  class Region *region;

  class MacroGrid *macro;
  int nvalue;                 // # of values, includes noise value
  int ncriteria;              // # of values tested, 1 for style value
  MacroGrid::Value *values;   // definitions of values
  double *rtol,*atol;         // tolerances of variation values
  int noiseflag;              // 1 if noise value is used
  double knoise;              // multiple of noise estimate in tolerance

  int *frozen;                // 1 for owned cells changed by action1

  bigint coarsen();
  bigint refine();
  void invoke_computes();
  int add_value(char *);
  int region_check(double *, double *);
  int decide_value(double, double, int);
  int decide_variation(double **, int, int);
  void fail(const char *, int, const char *, const char *arg = NULL);
  void value_error(const char *);
};

}

#endif
#endif

/* ERROR/WARNING messages:

E: Illegal ... command

Self-explanatory.  Check the input script syntax and compare to the
documentation for the command.  You can use -echo screen as a
debugging tool to see the actual command processed.

E: Cannot adapt macro grid when grid is not defined

Self-explanatory.

E: Adapt_macro group ID does not exist

Self-explanatory.

E: Adapt_macro is not yet supported with KOKKOS

The macro grid commands only operate on host data.

E: Adapt_macro value is not a compute or fix value, only c_ID, c_ID[N], f_ID, f_ID[N] can be used

Variables cannot be used to adapt the macro grid.

E: Adapt_macro uses fix ave/grid ID which is not computed at compatible time

The fix ave/grid must produce output on the timestep adapt_macro is
invoked, or on the timesteps fix adapt/macro is invoked.  The same
messages are printed for fix adapt/macro.

E: Adapt_macro uses fix ave/grid ID which has not produced output yet

Values of a fix ave/grid command can only be used after it has
produced output, e.g. after a run which ends on a multiple of its
Nfreq.  Before that it has no averaged values to compare.

*/
