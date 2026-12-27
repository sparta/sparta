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

#ifndef RAND_POOL_WRAP_H
#define RAND_POOL_WRAP_H

#include "pointers.h"
#include "kokkos_type.h"
#include "random_xoshiro.h"
#include "error.h"

namespace SPARTA_NS {

struct RandWrap {
  class RanXoshiro* rng;

  KOKKOS_INLINE_FUNCTION
  RandWrap() {
    rng = NULL;
  }

  KOKKOS_INLINE_FUNCTION
  double drand() {
    return rng->uniform();
  }

  KOKKOS_INLINE_FUNCTION
  double normal() {
    return rng->gaussian();
  }
};

// seed for a Kokkos::Random_XorShift64_Pool, used when SPARTA_KOKKOS_EXACT
//   is not set.  it is drawn from the style's host RNG, which the input
//   script's seed command determines through update->ranmaster, and mixed
//   with the processor rank so each rank gets its own streams.  a fixed seed
//   would make every Kokkos run ignore the seed command, so runs that differ
//   only in their seed would repeat the same trajectory.  advances random by
//   two draws

inline uint64_t kokkos_rand_pool_seed(RanXoshiro *random, int me)
{
  const uint64_t hi = static_cast<uint64_t>(random->uniform()*4294967296.0);
  const uint64_t lo = static_cast<uint64_t>(random->uniform()*4294967296.0);
  return ((hi << 32) | lo) ^
    (UINT64_C(0x9E3779B97F4A7C15) * static_cast<uint64_t>(me + 1));
}

class RandPoolWrap : protected Pointers {
 public:
  RandPoolWrap(int, class SPARTA *);
  ~RandPoolWrap();
  void destroy();
  void init(RanXoshiro*);

  KOKKOS_INLINE_FUNCTION
  RandWrap get_state() const
  {
#ifdef SPARTA_KOKKOS_GPU
    error->all(FLERR,"Cannot use RanXoshiro with GPUs");
#endif

    RandWrap rand_wrap;

    typedef Kokkos::Experimental::UniqueToken<
      DeviceType, Kokkos::Experimental::UniqueTokenScope::Global> unique_token_type;

#ifndef SPARTA_KOKKOS_GPU
    unique_token_type unique_token;
    int tid = unique_token.acquire();
    rand_wrap.rng = random_thr[tid];
    unique_token.release(tid);
#endif

    return rand_wrap;
  }

  KOKKOS_INLINE_FUNCTION
  void free_state(RandWrap) const
  {

  }

 private:
  class RanXoshiro **random_thr;
  int nthreads;
};

}

#endif

/* ERROR/WARNING messages:

*/
