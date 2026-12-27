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

#ifndef SPARTA_RAN_XOSHIRO_H
#define SPARTA_RAN_XOSHIRO_H

#include "stdint.h"

namespace SPARTA_NS {

// uniform random numbers of the xoshiro256++ generator of
//   Blackman and Vigna (2021), doi:10.1145/3460772

class RanXoshiro {
 public:
  RanXoshiro(int);
  RanXoshiro(double);
  ~RanXoshiro() {}
  void reset(double, int, int);

  // uniform RN in (0,1)
  // upper 52 bits + 1/2, so that neither 0 nor 1 is possible

  double uniform()
  {
    return (static_cast<double> (static_cast<int64_t> (next() >> 12)) + 0.5) *
      (1.0/4503599627370496.0);
  }

  double gaussian();
  double poisson(double);

 private:
  int save;
  double second;
  uint64_t s[4];                // state of the generator

  void set_state(uint64_t);

  static uint64_t rotl(uint64_t x, int k) {return (x << k) | (x >> (64-k));}

  // next 64 random bits

  uint64_t next()
  {
    uint64_t r = rotl(s[0]+s[3],23) + s[0];
    uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3],45);
    return r;
  }
};

}

#endif
