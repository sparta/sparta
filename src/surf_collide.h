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

#ifndef SPARTA_SURF_COLLIDE_H
#define SPARTA_SURF_COLLIDE_H

#include "pointers.h"
#include "particle.h"

namespace SPARTA_NS {

class SurfCollide : protected Pointers {
 public:
  char *id;
  char *style;

  int allowreact;           // 1 if allows for surface reactions
  int dynamicflag;          // 1 if any param is dynamically updated
  int transparent;          // 1 if transparent collision model
  int mirror_flag;          // 1 if this model does nothing but reflect the
                            //   velocity about the surface normal, so a caller
                            //   with an axis-aligned normal can negate one
                            //   velocity component instead of calling collide()
  int vector_flag;          // 0/1 if compute_vector() function exists
  int size_vector;          // length of global vector
  int kokkosable;           // 1 if Kokkos version
  int copy,copymode; // used by Kokkos, prevent deallocation of
                     //  base class when child copy is destroyed
  SurfCollide(class SPARTA *, int, char **);
  SurfCollide(class SPARTA *sparta) : Pointers(sparta) {} // needed for Kokkos
  virtual ~SurfCollide();
  virtual void init();
  virtual Particle::OnePart *collide(Particle::OnePart *&, double &,
                                     int, double *, int, int &) = 0;
  virtual void wrapper(Particle::OnePart *, double *, int *, double *) {}
  void persurf_wrapper(Particle::OnePart *, double *, int);
  int persurf_tsurf();
  double current_tsurf() { return tsurf; }

  // # of vib mode levels the last wrapper() call set, 0 if none

  virtual int levels_set() { return 0; }
  virtual void flags_and_coeffs(int *, double *) {}

  virtual void dynamic();
  void tally_reset();
  void tally_update();
  double compute_vector(int i);

  // nsingle = all collisions in one step

  bigint nsingle;

  // RNG used to scatter a particle, NULL for styles that do not scatter
  //   randomly; owned by this class, allocated by the styles that use it

  class RanKnuth *random;

 protected:

  // energy of a surface reaction's products on a wall that exchanges no
  //   energy with the gas: specular, adiabatic, piston

  int index_vibmode;            // fix vibmode attribute, -1 if none
  int index_ionambi,index_velambi;  // fix ambipolar attributes, -1 if none
  int pool_especies;            // ambipolar electron species, -1 if none

  void custom_update(Particle::OnePart *, int, double, double,
                     const double *, int, int, int);

  void pool_init();
  double pool_energy(Particle::OnePart *, int, const double *);
  int pool_needed(Particle::OnePart *, Particle::OnePart *, int);
  void pool_reshare(double, Particle::OnePart *, Particle::OnePart *,
                    const double *, const double *, const double *,
                    class RanKnuth *);
  void pool_cosine(double *, double, const double *, class RanKnuth *);
  double pool_beta(class RanKnuth *, double, double);

  // tallies for collisions
  // ntotal = cumulative nsingle across all steps
  // one,all used in compute_vector()

  bigint ntotal;
  double one[2],all[2];

  // variables used by all SC classes which define Tsurf

  int tmode;               // possible modes = NUMERIC,VAREQUAL,VARSURF,CUSTOM
  double tsurf;            // single value for NUMERIC or VAREQUAL
  char *tname;             // name for variable or custom attribute
  int tindex_var;          // index of variable
  int tindex_custom;       // index of custom attribute
  int tfreq;               // frequency to update variables
  int persurf_temperature; // 1 if VARSURF or CUSTOM
  int n_owned,n_localghost;  // # of owned and local+ghost variable values
   double *t_owned;        // values for VARSURF for owned surfs
  double *t_localghost;    // values for VARSURF for local+ghost surfs
  double *t_persurf;       // ptr to VARSURF or CUSTOM local values

  // functions used by all SC classes which define Tsurf

  void parse_tsurf(char *);
  void check_tsurf();
};

}

#endif

/* ERROR/WARNING messages:

E: Surf_collide ID must be alphanumeric or underscore characters

Self-explanatory.

*/
