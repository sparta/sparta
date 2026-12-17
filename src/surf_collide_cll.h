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

#ifdef SURF_COLLIDE_CLASS

SurfCollideStyle(cll,SurfCollideCLL)

#else

#ifndef SPARTA_SURF_COLLIDE_CLL_H
#define SPARTA_SURF_COLLIDE_CLL_H

#include "pointers.h"
#include "surf_collide.h"

namespace SPARTA_NS {

class SurfCollideCLL : public SurfCollide {
 public:
  SurfCollideCLL(class SPARTA *, int, char **);
  SurfCollideCLL(class SPARTA *sparta) : SurfCollide(sparta) {} // needed for Kokkos
  void init();
  Particle::OnePart *collide(Particle::OnePart *&, double &,
                             int, double *, int, int &);
  void wrapper(Particle::OnePart *, double *, int *, double*);
  void flags_and_coeffs(int *, double *);

 protected:
  double acc_n,acc_t,acc_rot,acc_vib;   // surface accomodation coeffs
  double vx,vy,vz;                      // translational velocity of surface
  double wx,wy,wz;                      // angular velocity of surface
  double px,py,pz;                      // point to rotate surface around
  double eccen;                         // 1 if fully diffuse scattering
                                        // < 1 if partial diffuse scattering

  int tflag,rflag;           // flags for translation and rotation
  int trflag;                // 1 if either tflag or rflag is set
  int pflag;                 // 1 if partially energy accommodation
                             // with partial/fully diffuse scattering

  double vstream[3];

  int index_vibmode;         // index of fix vibmode custom attribute, -1 if none
  int vibmode_set;           // 1 if cll() set the vib mode levels of
                             //   the last particle it scattered

  void cll(Particle::OnePart *, double *);

 public:
  int levels_set() { return vibmode_set; }
};

}

#endif
#endif

/* ERROR/WARNING messages:

E: Illegal ... command

Self-explanatory.  Check the input script syntax and compare to the
documentation for the command.  You can use -echo screen as a
command-line option when running SPARTA to see the offending line.

*/
