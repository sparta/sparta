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

#include "math.h"
#include "random_xoshiro.h"

using namespace SPARTA_NS;

/* ----------------------------------------------------------------------
   splitmix64 of Vigna (2015), https://prng.di.unimi.it/splitmix64.c, after
     Steele, Lea and Flood (2014), doi:10.1145/2660193.2660195
   next 64 bits for the state X, different for each X
------------------------------------------------------------------------- */

static uint64_t splitmix64(uint64_t &x)
{
  x += UINT64_C(0x9e3779b97f4a7c15);
  uint64_t z = x;
  z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
  return z ^ (z >> 31);
}

// all bits of 0.0 <= RSEED < 1.0 as an integer

static uint64_t seed_bits(double rseed)
{
  return static_cast<uint64_t> (rseed*9007199254740992.0);
}

/* ----------------------------------------------------------------------
   seed is an int
------------------------------------------------------------------------ */

RanXoshiro::RanXoshiro(int iseed)
{
  save = 0;
  set_state(static_cast<uint64_t> (iseed));
}

/* ----------------------------------------------------------------------
   assume 0.0 <= rseed < 1.0
------------------------------------------------------------------------ */

RanXoshiro::RanXoshiro(double rseed)
{
  save = 0;
  set_state(seed_bits(rseed));
}

/* ----------------------------------------------------------------------
   reset seed based on rseed and offset
   assume 0.0 <= rseed < 1.0, different offsets give different streams
   rseed is scrambled before offset is added, else the streams of one rseed
     could be those of a nearby one with another offset
   warmup the new RNG if requested
   typically used to setup one RN generator per proc or site or particle
------------------------------------------------------------------------ */

void RanXoshiro::reset(double rseed, int offset, int warmup)
{
  save = 0;
  uint64_t x = seed_bits(rseed);
  set_state(splitmix64(x) + static_cast<uint64_t> (offset));
  for (int i = 0; i < warmup; i++) uniform();
}

/* ----------------------------------------------------------------------
   fill the state from one number, which must not leave it all zero, by
     splitmix64 as Blackman and Vigna (2021) suggest
------------------------------------------------------------------------- */

void RanXoshiro::set_state(uint64_t x)
{
  for (int i = 0; i < 4; i++) s[i] = splitmix64(x);
}

/* ----------------------------------------------------------------------
   gaussian RN with zero mean and unit variance
------------------------------------------------------------------------- */

double RanXoshiro::gaussian()
{
  double first,v1,v2,rsq,fac;

  if (!save) {
    while (1) {
      v1 = 2.0*uniform()-1.0;
      v2 = 2.0*uniform()-1.0;
      rsq = v1*v1 + v2*v2;
      if (rsq < 1.0 && rsq != 0.0) break;
    }
    fac = sqrt(-2.0*log(rsq)/rsq);
    second = v1*fac;
    first = v2*fac;
    save = 1;
  } else {
    first = second;
    save = 0;
  }
  return first;
}

/* ----------------------------------------------------------------------
   Poisson RN with specified mean
   returned as a double with an exact integer value
   Knuth multiplication method for small mean,
   else normal approximation with continuity correction
------------------------------------------------------------------------- */

double RanXoshiro::poisson(double mean)
{
  if (mean <= 0.0) return 0.0;

  if (mean < 30.0) {
    double L = exp(-mean);
    double p = 1.0;
    int k = 0;
    do {
      k++;
      p *= uniform();
    } while (p > L);
    return (double) (k-1);
  }

  double value = floor(mean + sqrt(mean)*gaussian() + 0.5);
  if (value < 0.0) return 0.0;
  return value;
}
