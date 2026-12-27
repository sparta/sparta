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

#ifdef FIX_CLASS

FixStyle(field/forcing/grid,FixFieldForcingGrid)

#else

#ifndef SPARTA_FIX_FIELD_FORCING_GRID_H
#define SPARTA_FIX_FIELD_FORCING_GRID_H

#include "stdio.h"
#include "fix.h"

namespace SPARTA_NS {

class FixFieldForcingGrid : public Fix {
 public:
  FixFieldForcingGrid(class SPARTA *, int, char **);
  virtual ~FixFieldForcingGrid();
  int setmask();
  virtual void init();
  void compute_field();
  void post_run();
  virtual void grid_changed();
  void write_restart(FILE *);
  void restart(char *, int);
  double memory_usage();

 protected:
  int dimension;
  double epsilon,tau;          // forcing power and correlation time
  int nkvec;                   // # of forced wave vectors
  double **kvecs;              // integer wave vectors (stored as doubles)

  // Fourier coefficients of the forcing, one complex 3-vector per wave vector
  // f_r,f_i = Ornstein-Uhlenbeck state, persists from one invocation to next
  // prefacN_r,prefacN_i = solenoidal projection of f_r,f_i

  double **fr,**fi;
  double **prefacN_r,**prefacN_i;

  double lasttime;             // simulation time of last update or run start
  double pending;              // time elapsed since last update in prior runs
  int firstflag;               // 1 until coefficients are first updated
  int maxgrid;                 // allocated length of array_grid

  class RanXoshiro *random;

  double current_time();
  void advance_coeffs();
  virtual void grow_array_grid();
  virtual void zero_array_grid();
  virtual void evaluate_field();
};

}

#endif
#endif

/* ERROR/WARNING messages:

E: Illegal ... command

Self-explanatory.  Check the input script syntax and compare to the
documentation for the command.  You can use -echo screen as a
command-line option when running SPARTA to see the offending line.

E: Fix field/forcing/grid cannot be used with axisymmetric simulation

Self-explanatory.

E: Fix field/forcing/grid requires fully periodic simulation box

The forcing field is a sum of Fourier modes that are periodic in
every dimension of the simulation box.

E: Fix field/forcing/grid tau must be > 0.0

Self-explanatory.

E: Fix field/forcing/grid epsilon must be >= 0.0

Self-explanatory.

E: Fix field/forcing/grid wave vector cannot be (0,0,0)

A forced mode must have a non-zero wave vector.

E: Fix field/forcing/grid wave vector z component must be 0 for 2d

Self-explanatory.

E: Fix field/forcing/grid wave vectors do not match restart file

The fix stores its Fourier coefficients in restart files.  The fix
must be re-defined after read_restart with the same wave vectors.

E: Fix field/forcing/grid update interval Nfreq*dt must be < 2*tau

The explicit Ornstein-Uhlenbeck update used by this fix is unstable
for an update interval of 2*tau or larger.

E: Fix field/forcing/grid requires global field with Nfreq > 0

The forcing is time dependent, so the "global field grid" command must
specify how often to update it.

W: Fix field/forcing/grid update interval Nfreq*dt is larger than tau

The explicit Ornstein-Uhlenbeck update used by this fix is only
accurate when the time between forcing updates is small compared to
the correlation time tau.

*/
