/* -*- c++ -*- ----------------------------------------------------------
   SPARTA - Large-scale Atomic/Molecular Massively Parallel Simulator
   http://sparta.github.io, Sandia National Laboratories
   Steve Plimpton, sjplimp@gmail.com

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level SPARTA directory.
------------------------------------------------------------------------- */

#ifndef SPARTA_STYPE_KOKKOS_H
#define SPARTA_STYPE_KOKKOS_H

#include <Kokkos_Core.hpp>
#include <Kokkos_DualView.hpp>
#include <Kokkos_ScatterView.hpp>

#include "particle.h"
#include "grid.h"
#include "surf.h"
#include "spatype.h"
#include "accelerator_kokkos_defs.h"

#include <cstring>

// offset type for the Kokkos::Crs per-cell surf/split/sub lists.
// Under BIGBIG the total number of flattened entries on one rank can exceed
//   2^31, so the row_map offsets must be a bigint.  Under BIG they cannot, and
//   a 32-bit row_map halves the bytes touched by the per-particle surf
//   lookups in the move kernel.  All declarations of these Crs objects must
//   use this typedef so the device and host mirrors stay assignable.

#ifdef SPARTA_BIGBIG
typedef SPARTA_NS::bigint crs_size_type;
#else
typedef int crs_size_type;
#endif

#define NeighClusterSize 8

// SPARTA_KOKKOS_FIXED_LISTS restores the original fixed-size KKCopy arrays for
//   the per-type tally compute lists and for the per-style surf react lists,
//   in place of the runtime-sized device buffers that replaced them.  The
//   buffers exist to lift the instance caps below; the fixed arrays keep every
//   compute and surf react model inside the functor that is handed by value to
//   each kernel.
// Which is faster is a GPU question with no obvious answer: a smaller functor
//   can raise occupancy while costing data locality, and higher occupancy is
//   not the same thing as higher throughput.  Neither path has been measured
//   on an accelerator.  Both are kept so the two can be compared on real
//   hardware by rebuilding with -DSPARTA_KOKKOS_FIXED_LISTS, rather than by
//   reverting commits.

#ifdef SPARTA_KOKKOS_FIXED_LISTS
#define KOKKOS_MAX_SLIST 2
#define KOKKOS_MAX_BLIST 2
#define KOKKOS_MAX_GLIST 4
#define KOKKOS_MAX_SURF_REACT_PER_TYPE 2
#define KOKKOS_MAX_TOT_SURF_REACT 4
#endif

// architectures where the move kernel is dispatched with ATOMIC_REDUCTION = -1
//   (parallel_reduce) rather than atomics.  KokkosSPARTA::accelerator() clears
//   atomic_reduction for exactly these, and UpdateKokkos::move() reads the
//   per-step counters back from the reduction result only when it is clear.
//   The two decisions must agree or the counters come from the wrong place, so
//   the condition is spelled out once here instead of in both files.

#if defined(KOKKOS_ARCH_AMD_GFX940) || defined(KOKKOS_ARCH_AMD_GFX942) || \
    defined(KOKKOS_ARCH_AMD_GFX942_APU)
#define SPARTA_KOKKOS_REDUCE_ARCH 1
#else
#define SPARTA_KOKKOS_REDUCE_ARCH 0
#endif

// keep code called from the UpdateKokkos move loop out of line on HIP.
//   inlining it into the move kernel triggers an AMDGPU codegen bug (ROCm
//   6.4.x and 7.2.1, gfx908 and gfx942): lanes leaving the multi-exit loop
//   take the wrong branch.  See UpdateKokkos::surf_collide_dispatch()

#if defined(KOKKOS_ENABLE_HIP)
#define SPARTA_KOKKOS_HIP_NOINLINE __attribute__((noinline))
#else
#define SPARTA_KOKKOS_HIP_NOINLINE
#endif

// the active surf react models, as named by the eight classes that dispatch to
//   them: compute surf, and the seven surf collide models that support surface
//   chemistry.  Both representations are reached through these accessors, so
//   the device dispatch site in each of those classes is written exactly once
//   and the two modes cannot drift:
//
//     KK_SR_*    read on device, from the model's collide_kokkos()
//     KK_SR_H_*  the host image of the same models, used by the
//                pre_react()/post_react()/backup()/restore() lifecycle
//
//   under SPARTA_KOKKOS_FIXED_LISTS both are the same fixed KKCopy arrays, held
//   by value in the class; otherwise the device side reads the per-style device
//   buffer and the host side the host half of the same DualView.
// the accessors expand to member accesses only, and all eight classes spell
//   those members identically, so one definition here serves every one of them.

#ifdef SPARTA_KOKKOS_FIXED_LISTS

#define KK_SR_TYPE(n)     sr_type_list[n]
#define KK_SR_MAP(n)      sr_map[n]
#define KK_SR_GLOBAL(m)   sr_kk_global_copy[m].obj
#define KK_SR_PROB(m)     sr_kk_prob_copy[m].obj
#define KK_SR_ADSORB(m)   sr_kk_adsorb_copy[m].obj

#define KK_SR_H_TYPE(n)   sr_type_list[n]
#define KK_SR_H_MAP(n)    sr_map[n]
#define KK_SR_H_GLOBAL(m) sr_kk_global_copy[m].obj
#define KK_SR_H_PROB(m)   sr_kk_prob_copy[m].obj
#define KK_SR_H_ADSORB(m) sr_kk_adsorb_copy[m].obj

#else

#define KK_SR_TYPE(n)     d_sr_type_list[n]
#define KK_SR_MAP(n)      d_sr_map[n]
#define KK_SR_GLOBAL(m)   ((const SurfReactGlobalKokkos *) d_sr_global.data())[m]
#define KK_SR_PROB(m)     ((const SurfReactProbKokkos *) d_sr_prob.data())[m]
#define KK_SR_ADSORB(m)   ((const SurfReactAdsorbKokkos *) d_sr_adsorb.data())[m]

#define KK_SR_H_TYPE(n)   k_sr_type_list.view_host()[n]
#define KK_SR_H_MAP(n)    k_sr_map.view_host()[n]
#define KK_SR_H_GLOBAL(m) ((SurfReactGlobalKokkos *) k_sr_global.view_host().data())[m]
#define KK_SR_H_PROB(m)   ((SurfReactProbKokkos *) k_sr_prob.view_host().data())[m]
#define KK_SR_H_ADSORB(m) ((SurfReactAdsorbKokkos *) k_sr_adsorb.view_host().data())[m]

#endif

namespace Kokkos {
  static auto NoInit = [](std::string const& label) {
    return Kokkos::view_alloc(Kokkos::WithoutInitializing, label);
  };
}

  struct sparta_float3 {
    float x,y,z;
    KOKKOS_INLINE_FUNCTION
    sparta_float3():x(0.0f),y(0.0f),z(0.0f) {}

    KOKKOS_INLINE_FUNCTION
    void operator += (const sparta_float3& tmp) {
      x+=tmp.x;
      y+=tmp.y;
      z+=tmp.z;
    }
    KOKKOS_INLINE_FUNCTION
    void operator = (const sparta_float3& tmp) {
      x=tmp.x;
      y=tmp.y;
      z=tmp.z;
    }
  };

  struct sparta_double3 {
    double x,y,z;
    KOKKOS_INLINE_FUNCTION
    sparta_double3():x(0.0),y(0.0),z(0.0) {}

    KOKKOS_INLINE_FUNCTION
    void operator += (const sparta_double3& tmp) {
      x+=tmp.x;
      y+=tmp.y;
      z+=tmp.z;
    }
    KOKKOS_INLINE_FUNCTION
    void operator = (const sparta_double3& tmp) {
      x=tmp.x;
      y=tmp.y;
      z=tmp.z;
    }
  };

// set SPAHostype and DeviceType from Kokkos Default Types
typedef Kokkos::DefaultExecutionSpace SPADeviceType;
typedef Kokkos::HostSpace::execution_space SPAHostType;

typedef SPADeviceType DeviceType;

// view types that index with 64-bit integers, under SPARTA_BIGBIG
//
// Kokkos::View computes the offset of an element in the common type of the
//   index arguments, so view(i,j) with two int indices does the arithmetic
//   in 32-bit integers and wraps around once a view holds more than 2^31
//   elements.  The legacy View implementation, removed in Kokkos 5.3, used
//   64-bit offsets.  The shortcut is only taken for the padded layouts that
//   Kokkos::LayoutLeft and Kokkos::LayoutRight map to (and for LayoutStride).
//   Requesting the unpadded layouts and an explicit 64-bit index type instead,
//   which needs the mdspan-style View template arguments, makes Kokkos convert
//   the indices to that type before computing the offset.
// use the KKBig* types for views that can grow beyond 2^31 elements on one
//   rank, i.e. per-cell x something or per-particle x something, assuming up
//   to 2^31 particles per rank (particle->nlocal is an int) and fewer cells;
//   keep the regular types for small tables
// 64-bit indexing is slower, so only SPARTA_BIGBIG builds, which are meant
//   for the largest problems, get it.  Otherwise the KKBig* types are the
//   regular Kokkos views with the same data, and nothing changes.
// under SPARTA_BIGBIG a 64-bit view converts implicitly to a regular one,
//   which then indexes with 32-bit arithmetic again: declare every copy
//   (member, functor field, function argument) with the KKBig* type too

#ifdef SPARTA_BIGBIG

template<class ArrayLayout> struct KKUnpaddedLayout;

template<> struct KKUnpaddedLayout<Kokkos::LayoutLeft> {
  typedef Kokkos::layout_left type;
};

template<> struct KKUnpaddedLayout<Kokkos::LayoutRight> {
  typedef Kokkos::layout_right type;
};

template<class ValueType, int Rank, class ArrayLayout, class MemorySpace,
         class MemoryTraits = Kokkos::MemoryTraits<>>
using KKBigView =
  Kokkos::View<ValueType,
               Kokkos::dextents<int64_t,Rank>,
               typename KKUnpaddedLayout<ArrayLayout>::type,
               Kokkos::Experimental::Accessor<ValueType,MemorySpace,MemoryTraits>>;

// extents with NDynamic leading dimensions set at run time and a trailing
//   dimension of Last fixed at compile time, for KKBigViewFixedLast

template<class IndexType, int NDynamic, std::size_t Last, std::size_t... Dynamic>
struct KKBigExtents :
  KKBigExtents<IndexType,NDynamic-1,Last,Kokkos::dynamic_extent,Dynamic...> {};

template<class IndexType, std::size_t Last, std::size_t... Dynamic>
struct KKBigExtents<IndexType,0,Last,Dynamic...> {
  typedef Kokkos::extents<IndexType,Dynamic...,Last> type;
};

// the same as KKBigView for a view whose last dimension is fixed at compile
//   time: Kokkos::View<double*[3],...> becomes KKBigViewFixedLast<double,1,3,...>

template<class ValueType, int Rank, std::size_t Last, class ArrayLayout,
         class MemorySpace, class MemoryTraits = Kokkos::MemoryTraits<>>
using KKBigViewFixedLast =
  Kokkos::View<ValueType,
               typename KKBigExtents<int64_t,Rank,Last>::type,
               typename KKUnpaddedLayout<ArrayLayout>::type,
               Kokkos::Experimental::Accessor<ValueType,MemorySpace,MemoryTraits>>;

// a strided view, e.g. a column of a KKBigView

template<class ValueType, int Rank, class MemorySpace,
         class MemoryTraits = Kokkos::MemoryTraits<>>
using KKBigViewStrided =
  Kokkos::View<ValueType,
               Kokkos::dextents<int64_t,Rank>,
               Kokkos::layout_stride,
               Kokkos::Experimental::Accessor<ValueType,MemorySpace,MemoryTraits>>;

// a dual view whose device and host views both index with 64-bit arithmetic
// only use its t_dev, t_host, t_dev_const and t_host_const: in Kokkos 5.3
//   the _um and _randomread typedefs of a DualView drop the index type, so
//   SPARTA_BIGVIEW_TYPES spells those with KKBigView

template<class ValueType, int Rank, class ArrayLayout, class Device>
using KKBigDualView =
  Kokkos::DualView<ValueType,
                   Kokkos::dextents<int64_t,Rank>,
                   typename KKUnpaddedLayout<ArrayLayout>::type,
                   Kokkos::Experimental::Accessor<ValueType,
                     typename Device::memory_space,Kokkos::MemoryTraits<>>>;

// the view names of a dual view tdual_SUFFIX made with KKBigDualView, in the
//   memory space of its t_dev (VIEW = t_dev) or t_host (VIEW = t_host)

#define SPARTA_BIGVIEW_TYPES(TYPE, RANK, LAYOUT, VIEW, SUFFIX) \
typedef typename tdual_##SUFFIX::VIEW t_##SUFFIX; \
typedef typename tdual_##SUFFIX::VIEW##_const t_##SUFFIX##_const; \
typedef KKBigView<TYPE, RANK, LAYOUT, typename tdual_##SUFFIX::VIEW::memory_space, \
  Kokkos::MemoryTraits<Kokkos::Unmanaged>> t_##SUFFIX##_um; \
typedef KKBigView<const TYPE, RANK, LAYOUT, typename tdual_##SUFFIX::VIEW::memory_space, \
  Kokkos::MemoryTraits<Kokkos::Unmanaged>> t_##SUFFIX##_const_um; \
typedef KKBigView<const TYPE, RANK, LAYOUT, typename tdual_##SUFFIX::VIEW::memory_space, \
  Kokkos::MemoryTraits<Kokkos::RandomAccess>> t_##SUFFIX##_randomread;

#else

// the regular views: TYPE with RANK stars, e.g. double**

template<class ValueType, int Rank>
struct KKDataType {
  typedef typename KKDataType<ValueType,Rank-1>::type *type;
};

template<class ValueType>
struct KKDataType<ValueType,0> {
  typedef ValueType type;
};

template<class ValueType, int Rank, class ArrayLayout, class MemorySpace,
         class MemoryTraits = Kokkos::MemoryTraits<>>
using KKBigView =
  Kokkos::View<typename KKDataType<ValueType,Rank>::type,
               ArrayLayout,MemorySpace,MemoryTraits>;

template<class ValueType, int Rank, std::size_t Last, class ArrayLayout,
         class MemorySpace, class MemoryTraits = Kokkos::MemoryTraits<>>
using KKBigViewFixedLast =
  Kokkos::View<typename KKDataType<ValueType,Rank>::type[Last],
               ArrayLayout,MemorySpace,MemoryTraits>;

template<class ValueType, int Rank, class MemorySpace,
         class MemoryTraits = Kokkos::MemoryTraits<>>
using KKBigViewStrided =
  Kokkos::View<typename KKDataType<ValueType,Rank>::type,
               Kokkos::LayoutStride,MemorySpace,MemoryTraits>;

template<class ValueType, int Rank, class ArrayLayout, class Device>
using KKBigDualView =
  Kokkos::DualView<typename KKDataType<ValueType,Rank>::type,ArrayLayout,Device>;

#define SPARTA_BIGVIEW_TYPES(TYPE, RANK, LAYOUT, VIEW, SUFFIX) \
typedef typename tdual_##SUFFIX::VIEW t_##SUFFIX; \
typedef typename tdual_##SUFFIX::VIEW##_const t_##SUFFIX##_const; \
typedef typename tdual_##SUFFIX::VIEW##_um t_##SUFFIX##_um; \
typedef typename tdual_##SUFFIX::VIEW##_const_um t_##SUFFIX##_const_um; \
typedef typename tdual_##SUFFIX::VIEW##_const_randomread t_##SUFFIX##_randomread;

#endif

// TEMPORARY WORKAROUND (KK_SCATTER_INDEX): Kokkos::Experimental::ScatterView
//   does not accept views with an explicit index type.  Until it does, the
//   64-bit views behind ScatterViews are wrapped in a regular ScatterView,
//   and every access to one is indexed with a first index of this type,
//   which makes Kokkos compute the offset in 64-bit arithmetic (the common
//   type of the indices).  Revert by grepping for KK_SCATTER_INDEX once
//   ScatterView supports an explicit index type.
// the duplicated ScatterView (host backends) holds nthreads x the view, so it
//   can exceed 2^31 elements in any build; the bundled Kokkos indexes it with
//   64-bit offsets (KOKKOS_IMPL_SCATTER_VIEW_DUPLICATED_INT64_OFFSETS), while
//   with another Kokkos only SPARTA_BIGBIG builds get them, from this type

#ifdef SPARTA_BIGBIG
typedef int64_t kk_scatter_index;
#else
typedef int kk_scatter_index;
#endif

// set ExecutionSpace stuct with variable "space"

template<class Device>
struct ExecutionSpaceFromDevice;

template<>
struct ExecutionSpaceFromDevice<SPAHostType> {
  static const SPARTA_NS::ExecutionSpace space = SPARTA_NS::Host;
};

#ifdef KOKKOS_ENABLE_CUDA
template<>
struct ExecutionSpaceFromDevice<Kokkos::Cuda> {
  static const SPARTA_NS::ExecutionSpace space = SPARTA_NS::Device;
};
#elif defined(KOKKOS_ENABLE_HIP)
template<>
struct ExecutionSpaceFromDevice<Kokkos::HIP> {
  static const SPARTA_NS::ExecutionSpace space = SPARTA_NS::Device;
};
#elif defined(KOKKOS_ENABLE_SYCL)
template<>
struct ExecutionSpaceFromDevice<Kokkos::SYCL> {
  static const SPARTA_NS::ExecutionSpace space = SPARTA_NS::Device;
};
#elif defined(KOKKOS_ENABLE_OPENMPTARGET)
template<>
struct ExecutionSpaceFromDevice<Kokkos::Experimental::OpenMPTarget> {
  static const SPARTA_NS::ExecutionSpace space = SPARTA_NS::Device;
};
#endif

// set host pinned space
#if defined(KOKKOS_ENABLE_CUDA)
typedef Kokkos::CudaHostPinnedSpace SPAPinnedHostType;
#elif defined(KOKKOS_ENABLE_HIP)
typedef Kokkos::HIPHostPinnedSpace SPAPinnedHostType;
#elif defined(KOKKOS_ENABLE_SYCL)
typedef Kokkos::SYCLHostUSMSpace SPAPinnedHostType;
#elif defined(KOKKOS_ENABLE_OPENMPTARGET)
typedef Kokkos::Serial SPAPinnedHostType;
#endif

// Kokkos generators can return drand() == 0.0 or 1.0 (urand64()/MAX_URAND64
//   rounds to 1.0 for the top ~1000 values), unlike the (0,1) range of RanKnuth
// use these where an endpoint is fatal: log(), array index, discrete energy draws

namespace SPARTA_NS {

template<class RNG>
KOKKOS_INLINE_FUNCTION
double drand_open(RNG &rng)
{
  // clamp to [2^-64, 1-2^-53] without branches: the two early returns this
  //   replaced made nvcc duplicate surface-reaction code inlined into the
  //   move kernels.  The result is unchanged: drand() never returns a value
  //   strictly between 0.0 and 2^-64 (its smallest nonzero value is
  //   1/(2^64-1)), and 1-2^-53 is the largest double below 1.0

  return Kokkos::fmin(Kokkos::fmax(rng.drand(), 0x1.0p-64), 1.0 - 0x1.0p-53);
}

// random integer in [0,n-1], never n, even if n*drand() rounds up to n

template<class RNG>
KOKKOS_INLINE_FUNCTION
int rand_index(RNG &rng, int n)
{
  const int i = static_cast<int> (n*rng.drand());
  return (i < n) ? i : n-1;
}

// pinned host views for staging MPI buffers when not GPU-aware
// pinned so host <--> device copies run at full speed and need no extra
//   staging copy; allocation is expensive, so only grow these, never shrink
// SharedHostPinnedSpace is plain HostSpace on host-only builds

#ifdef KOKKOS_HAS_SHARED_HOST_PINNED_SPACE
typedef Kokkos::SharedHostPinnedSpace SPAPinnedHostSpace;
#else
typedef Kokkos::HostSpace SPAPinnedHostSpace;
#endif
typedef Kokkos::View<char*, SPAPinnedHostSpace> t_char_1d_pinned;
typedef Kokkos::View<int*, SPAPinnedHostSpace> t_int_1d_pinned;
}

// Determine memory traits for atomic arrays
template<int NEED_ATOMICS>
struct AtomicView {
  enum {value = Kokkos::Unmanaged};
};

template<>
struct AtomicView<1> {
  enum {value = Kokkos::Atomic|Kokkos::Unmanaged};
};

template<>
struct AtomicView<-1> {
  enum {value = Kokkos::Atomic|Kokkos::Unmanaged};
};

// Determine memory traits for array
// Do atomic trait when running with CUDA
template<int NEED_ATOMICS, class DeviceType>
struct AtomicDup {
  using value = Kokkos::Experimental::ScatterNonAtomic;
};

#ifdef KOKKOS_ENABLE_CUDA
template<>
struct AtomicDup<1,Kokkos::Cuda> {
  using value = Kokkos::Experimental::ScatterAtomic;
};

template<>
struct AtomicDup<-1,Kokkos::Cuda> {
  using value = Kokkos::Experimental::ScatterAtomic;
};
#elif defined(KOKKOS_ENABLE_HIP)
template<>
struct AtomicDup<1,Kokkos::HIP> {
  using value = Kokkos::Experimental::ScatterAtomic;
};

template<>
struct AtomicDup<-1,Kokkos::HIP> {
  using value = Kokkos::Experimental::ScatterAtomic;
};
#elif defined(KOKKOS_ENABLE_SYCL)
template<>
struct AtomicDup<1,Kokkos::SYCL> {
  using value = Kokkos::Experimental::ScatterAtomic;
};

template<>
struct AtomicDup<-1,Kokkos::SYCL> {
  using value = Kokkos::Experimental::ScatterAtomic;
};
#elif defined(KOKKOS_ENABLE_OPENMPTARGET)
template<>
struct AtomicDup<1,Kokkos::Experimental::OpenMPTarget> {
  using value = Kokkos::Experimental::ScatterAtomic;
};

template<>
struct AtomicDup<-1,Kokkos::Experimental::OpenMPTarget> {
  using value = Kokkos::Experimental::ScatterAtomic;
};
#endif

#ifdef SPARTA_KOKKOS_USE_ATOMICS

#ifdef KOKKOS_ENABLE_OPENMP
template<>
struct AtomicDup<1,Kokkos::OpenMP> {
  using value = Kokkos::Experimental::ScatterAtomic;
};

template<>
struct AtomicDup<-1,Kokkos::OpenMP> {
  using value = Kokkos::Experimental::ScatterAtomic;
};
#endif

#ifdef KOKKOS_ENABLE_THREADS
template<>
struct AtomicDup<1,Kokkos::Threads> {
  using value = Kokkos::Experimental::ScatterAtomic;
};

template<>
struct AtomicDup<-1,Kokkos::Threads> {
  using value = Kokkos::Experimental::ScatterAtomic;
};
#endif

#endif


// Determine duplication traits for array
// Use duplication when running threaded and not using atomics
template<int NEED_ATOMICS, class DeviceType>
struct NeedDup {
  using value = Kokkos::Experimental::ScatterNonDuplicated;
};

#ifndef SPARTA_KOKKOS_USE_ATOMICS

#ifdef KOKKOS_ENABLE_OPENMP
template<>
struct NeedDup<1,Kokkos::OpenMP> {
  using value = Kokkos::Experimental::ScatterDuplicated;
};

template<>
struct NeedDup<-1,Kokkos::OpenMP> {
  using value = Kokkos::Experimental::ScatterDuplicated;
};
#endif

#ifdef KOKKOS_ENABLE_THREADS
template<>
struct NeedDup<1,Kokkos::Threads> {
  using value = Kokkos::Experimental::ScatterDuplicated;
};

template<>
struct NeedDup<-1,Kokkos::Threads> {
  using value = Kokkos::Experimental::ScatterDuplicated;
};
#endif

#endif

template<typename value, typename T1, typename T2>
class ScatterViewHelper {};

template<typename T1, typename T2>
class ScatterViewHelper<Kokkos::Experimental::ScatterDuplicated,T1,T2> {
public:
  KOKKOS_INLINE_FUNCTION
  static T1 get(const T1 &dup, const T2 & /*nondup*/) {
    return dup;
  }
};

template<typename T1, typename T2>
class ScatterViewHelper<Kokkos::Experimental::ScatterNonDuplicated,T1,T2> {
public:
  KOKKOS_INLINE_FUNCTION
  static T2 get(const T1 & /*dup*/, const T2 &nondup) {
    return nondup;
  }
};


// define precision

#ifndef SPA_PRECISION
#define SPA_PRECISION 2
#endif
#if SPA_PRECISION==1
typedef float SPARTA_FLOAT;
#else
typedef double SPARTA_FLOAT;
#endif

#ifndef PREC_FORCE
#define PREC_FORCE SPA_PRECISION
#endif

#if PREC_FORCE==1
typedef float F_FLOAT;
#else
typedef double F_FLOAT;
#endif

#ifndef PREC_ENERGY
#define PREC_ENERGY SPA_PRECISION
#endif

#if PREC_ENERGY==1
typedef float E_FLOAT;
#else
typedef double E_FLOAT;
#endif

struct s_EV_FLOAT {
  E_FLOAT evdwl;
  E_FLOAT ecoul;
  E_FLOAT v[6];
  KOKKOS_INLINE_FUNCTION
  s_EV_FLOAT() {
    evdwl = 0;
    ecoul = 0;
    v[0] = 0; v[1] = 0; v[2] = 0;
    v[3] = 0; v[4] = 0; v[5] = 0;
  }

  KOKKOS_INLINE_FUNCTION
  void operator+=(const s_EV_FLOAT &rhs) {
    evdwl += rhs.evdwl;
    ecoul += rhs.ecoul;
    v[0] += rhs.v[0];
    v[1] += rhs.v[1];
    v[2] += rhs.v[2];
    v[3] += rhs.v[3];
    v[4] += rhs.v[4];
    v[5] += rhs.v[5];
  }
};
typedef struct s_EV_FLOAT EV_FLOAT;

#ifndef PREC_POS
#define PREC_POS SPA_PRECISION
#endif

#if PREC_POS==1
typedef float X_FLOAT;
#else
typedef double X_FLOAT;
#endif

#ifndef PREC_VELOCITIES
#define PREC_VELOCITIES SPA_PRECISION
#endif

#if PREC_VELOCITIES==1
typedef float V_FLOAT;
#else
typedef double V_FLOAT;
#endif

#if PREC_KSPACE==1
typedef float K_FLOAT;
#else
typedef double K_FLOAT;
#endif

// ------------------------------------------------------------------------

// SPARTA types

namespace SPARTA_NS {

  typedef Kokkos::
    DualView<Particle::OnePart*, DeviceType::array_layout, DeviceType> tdual_particle_1d;
  typedef tdual_particle_1d::t_dev t_particle_1d;
  typedef tdual_particle_1d::t_host t_host_particle_1d;

  typedef Kokkos::
    DualView<Particle::OnePart**, DeviceType::array_layout, DeviceType> tdual_particle_2d;
  typedef tdual_particle_2d::t_dev t_particle_2d;
  typedef tdual_particle_2d::t_host t_host_particle_2d;

  // per-cell particle lists that can exceed 2^31 entries, see KKBigView
  typedef KKBigDualView<Particle::OnePart, 2, DeviceType::array_layout, DeviceType>
    tdual_particle_2d_big;
  typedef tdual_particle_2d_big::t_dev t_particle_2d_big;
  typedef tdual_particle_2d_big::t_host t_host_particle_2d_big;

  typedef Kokkos::
    DualView<Particle::Species*, DeviceType::array_layout, DeviceType> tdual_species_1d;
  typedef tdual_species_1d::t_dev t_species_1d;
  typedef tdual_species_1d::t_dev_const t_species_1d_const;
  typedef tdual_species_1d::t_host t_host_species_1d;

  typedef Kokkos::
    DualView<Grid::ChildCell*, DeviceType::array_layout, DeviceType> tdual_cell_1d;
  typedef tdual_cell_1d::t_dev t_cell_1d;
  typedef tdual_cell_1d::t_host t_host_cell_1d;

  typedef Kokkos::
    DualView<Grid::ChildInfo*, DeviceType::array_layout, DeviceType> tdual_cinfo_1d;
  typedef tdual_cinfo_1d::t_dev t_cinfo_1d;
  typedef tdual_cinfo_1d::t_host t_host_cinfo_1d;

  typedef Kokkos::
    DualView<Grid::SplitInfo*, DeviceType::array_layout, DeviceType> tdual_sinfo_1d;
  typedef tdual_sinfo_1d::t_dev t_sinfo_1d;
  typedef tdual_sinfo_1d::t_host t_host_sinfo_1d;

  typedef Kokkos::
    DualView<Grid::ParentCell*, DeviceType::array_layout, DeviceType> tdual_pcell_1d;
  typedef tdual_pcell_1d::t_dev t_pcell_1d;
  typedef tdual_pcell_1d::t_host t_host_pcell_1d;

  typedef Kokkos::
    DualView<Grid::ParentLevel*, DeviceType::array_layout, DeviceType> tdual_plevel_1d;
  typedef tdual_plevel_1d::t_dev t_plevel_1d;
  typedef tdual_plevel_1d::t_host t_host_plevel_1d;

  typedef Kokkos::
    DualView<Surf::Line*, DeviceType::array_layout, DeviceType> tdual_line_1d;
  typedef tdual_line_1d::t_dev t_line_1d;
  typedef tdual_line_1d::t_host t_host_line_1d;

  typedef Kokkos::
    DualView<Surf::Tri*, DeviceType::array_layout, DeviceType> tdual_tri_1d;
  typedef tdual_tri_1d::t_dev t_tri_1d;
  typedef tdual_tri_1d::t_host t_host_tri_1d;

  // device-callable equivalent of Compute::ubuf, used by the KOKKOS tally
  //   computes to pack ints into a double buf slot from within
  //   KOKKOS_INLINE_FUNCTION methods.  Compute::ubuf's constructors are
  //   host-only, which nvcc tolerates but hipcc rejects, so the bit pattern
  //   is reproduced here as a KOKKOS_INLINE_FUNCTION union instead.

  union d_ubuf {
    double d;
    int64_t i;
    KOKKOS_INLINE_FUNCTION d_ubuf(double arg) : d(arg) {}
    KOKKOS_INLINE_FUNCTION d_ubuf(int64_t arg) : i(arg) {}
    KOKKOS_INLINE_FUNCTION d_ubuf(int arg) : i(arg) {}
    KOKKOS_INLINE_FUNCTION d_ubuf(uint32_t arg) : i(arg) {}
    KOKKOS_INLINE_FUNCTION d_ubuf(uint64_t arg) : i(arg) {}
  };
}

template <class DeviceType>
struct ArrayTypes;

template <>
struct ArrayTypes<DeviceType> {

// scalar types

typedef Kokkos::
  DualView<int, DeviceType::array_layout, DeviceType> tdual_int_scalar;
typedef tdual_int_scalar::t_dev t_int_scalar;
typedef tdual_int_scalar::t_dev_const t_int_scalar_const;
typedef tdual_int_scalar::t_dev_um t_int_scalar_um;
typedef tdual_int_scalar::t_dev_const_um t_int_scalar_const_um;

typedef Kokkos::
  DualView<SPARTA_NS::bigint, DeviceType::array_layout, DeviceType> tdual_bigint_scalar;
typedef tdual_bigint_scalar::t_dev t_bigint_scalar;
typedef tdual_bigint_scalar::t_dev_const t_bigint_scalar_const;
typedef tdual_bigint_scalar::t_dev_um t_bigint_scalar_um;
typedef tdual_bigint_scalar::t_dev_const_um t_bigint_scalar_const_um;

typedef Kokkos::
  DualView<SPARTA_FLOAT, DeviceType::array_layout, DeviceType>
  tdual_float_scalar;
typedef tdual_float_scalar::t_dev t_float_scalar;
typedef tdual_float_scalar::t_dev_const t_float_scalar_const;
typedef tdual_float_scalar::t_dev_um t_float_scalar_um;
typedef tdual_float_scalar::t_dev_const_um t_float_scalar_const_um;

// generic array types

typedef Kokkos::
  DualView<char*, DeviceType::array_layout, DeviceType> tdual_char_1d;
typedef tdual_char_1d::t_dev t_char_1d;
typedef tdual_char_1d::t_dev_const t_char_1d_const;
typedef tdual_char_1d::t_dev_um t_char_1d_um;
typedef tdual_char_1d::t_dev_const_um t_char_1d_const_um;
typedef tdual_char_1d::t_dev_const_randomread t_char_1d_randomread;

typedef Kokkos::
  DualView<int*, DeviceType::array_layout, DeviceType> tdual_int_1d;
typedef tdual_int_1d::t_dev t_int_1d;
typedef tdual_int_1d::t_dev_const t_int_1d_const;
typedef tdual_int_1d::t_dev_um t_int_1d_um;
typedef tdual_int_1d::t_dev_const_um t_int_1d_const_um;
typedef tdual_int_1d::t_dev_const_randomread t_int_1d_randomread;

typedef Kokkos::
  DualView<SPARTA_NS::bigint*, DeviceType::array_layout, DeviceType> tdual_bigint_1d;
typedef tdual_bigint_1d::t_dev t_bigint_1d;
typedef tdual_bigint_1d::t_dev_const t_bigint_1d_const;
typedef tdual_bigint_1d::t_dev_um t_bigint_1d_um;
typedef tdual_bigint_1d::t_dev_const_um t_bigint_1d_const_um;
typedef tdual_bigint_1d::t_dev_const_randomread t_bigint_1d_randomread;

typedef Kokkos::
  DualView<int*[3], DeviceType::array_layout, DeviceType> tdual_int_1d_3;
typedef tdual_int_1d_3::t_dev t_int_1d_3;
typedef tdual_int_1d_3::t_dev_const t_int_1d_3_const;
typedef tdual_int_1d_3::t_dev_um t_int_1d_3_um;
typedef tdual_int_1d_3::t_dev_const_um t_int_1d_3_const_um;
typedef tdual_int_1d_3::t_dev_const_randomread t_int_1d_3_randomread;

typedef Kokkos::
  DualView<int**, Kokkos::LayoutRight, DeviceType> tdual_int_2d_lr;
typedef tdual_int_2d_lr::t_dev t_int_2d_lr;
typedef tdual_int_2d_lr::t_dev_const t_int_2d_const_lr;
typedef tdual_int_2d_lr::t_dev_um t_int_2d_um_lr;
typedef tdual_int_2d_lr::t_dev_const_um t_int_2d_const_um_lr;
typedef tdual_int_2d_lr::t_dev_const_randomread t_int_2d_randomread_lr;

typedef Kokkos::
  DualView<int**, DeviceType::array_layout, DeviceType> tdual_int_2d;
typedef tdual_int_2d::t_dev t_int_2d;
typedef tdual_int_2d::t_dev_const t_int_2d_const;
typedef tdual_int_2d::t_dev_um t_int_2d_um;
typedef tdual_int_2d::t_dev_const_um t_int_2d_const_um;
typedef tdual_int_2d::t_dev_const_randomread t_int_2d_randomread;

typedef Kokkos::
  DualView<SPARTA_NS::cellint*, DeviceType::array_layout, DeviceType>
  tdual_cellint_1d;
typedef tdual_cellint_1d::t_dev t_cellint_1d;
typedef tdual_cellint_1d::t_dev_const t_cellint_1d_const;
typedef tdual_cellint_1d::t_dev_um t_cellint_1d_um;
typedef tdual_cellint_1d::t_dev_const_um t_cellint_1d_const_um;
typedef tdual_cellint_1d::t_dev_const_randomread t_cellint_1d_randomread;

typedef Kokkos::
  DualView<SPARTA_NS::surfint*, DeviceType::array_layout, DeviceType>
  tdual_surfint_1d;
typedef tdual_surfint_1d::t_dev t_surfint_1d;
typedef tdual_surfint_1d::t_dev_const t_surfint_1d_const;
typedef tdual_surfint_1d::t_dev_um t_surfint_1d_um;
typedef tdual_surfint_1d::t_dev_const_um t_surfint_1d_const_um;
typedef tdual_surfint_1d::t_dev_const_randomread t_surfint_1d_randomread;

// 1d float array n

typedef Kokkos::DualView<SPARTA_FLOAT*, DeviceType::array_layout, DeviceType> tdual_float_1d;
typedef tdual_float_1d::t_dev t_float_1d;
typedef tdual_float_1d::t_dev_const t_float_1d_const;
typedef tdual_float_1d::t_dev_um t_float_1d_um;
typedef tdual_float_1d::t_dev_const_um t_float_1d_const_um;
typedef tdual_float_1d::t_dev_const_randomread t_float_1d_randomread;

//1d float array strided
typedef Kokkos::DualView<SPARTA_FLOAT*, Kokkos::LayoutStride, DeviceType> tdual_float_1d_strided;
typedef tdual_float_1d_strided::t_dev t_float_1d_strided;
typedef tdual_float_1d_strided::t_dev_um t_float_1d_strided_um;

// 1d float array n[3]

typedef Kokkos::DualView<SPARTA_FLOAT*[3], DeviceType::array_layout, DeviceType> tdual_float_1d_3;
typedef tdual_float_1d_3::t_dev t_float_1d_3;
typedef tdual_float_1d_3::t_dev_const t_float_1d_3_const;
typedef tdual_float_1d_3::t_dev_um t_float_1d_3_um;
typedef tdual_float_1d_3::t_dev_const_um t_float_1d_3_const_um;
typedef tdual_float_1d_3::t_dev_const_randomread t_float_1d_3_randomread;

//2d float array n
typedef Kokkos::DualView<SPARTA_FLOAT**, DeviceType::array_layout, DeviceType> tdual_float_2d;
typedef tdual_float_2d::t_dev t_float_2d;
typedef tdual_float_2d::t_dev_const t_float_2d_const;
typedef tdual_float_2d::t_dev_um t_float_2d_um;
typedef tdual_float_2d::t_dev_const_um t_float_2d_const_um;
typedef tdual_float_2d::t_dev_const_randomread t_float_2d_randomread;

//2d float array n Kokkos::LayoutRight
typedef Kokkos::DualView<F_FLOAT**, Kokkos::LayoutRight, DeviceType> tdual_float_2d_lr;
typedef tdual_float_2d_lr::t_dev t_float_2d_lr;
typedef tdual_float_2d_lr::t_dev_const t_float_2d_lr_const;
typedef tdual_float_2d_lr::t_dev_um t_float_2d_lr_um;
typedef tdual_float_2d_lr::t_dev_const_um t_float_2d_lr_const_um;
typedef tdual_float_2d_lr::t_dev_const_randomread t_float_2d_lr_randomread;

//3d float array n
typedef Kokkos::DualView<SPARTA_FLOAT***, DeviceType::array_layout, DeviceType> tdual_float_3d;
typedef tdual_float_3d::t_dev t_float_3d;
typedef tdual_float_3d::t_dev_const t_float_3d_const;
typedef tdual_float_3d::t_dev_um t_float_3d_um;
typedef tdual_float_3d::t_dev_const_um t_float_3d_const_um;
typedef tdual_float_3d::t_dev_const_randomread t_float_3d_randomread;

// views that can grow beyond 2^31 elements, see KKBigView

typedef KKBigDualView<int, 2, DeviceType::array_layout, DeviceType> tdual_int_2d_big;
SPARTA_BIGVIEW_TYPES(int, 2, DeviceType::array_layout, t_dev, int_2d_big)

typedef KKBigDualView<int, 2, Kokkos::LayoutRight, DeviceType> tdual_int_2d_lr_big;
SPARTA_BIGVIEW_TYPES(int, 2, Kokkos::LayoutRight, t_dev, int_2d_lr_big)

typedef KKBigDualView<int, 3, DeviceType::array_layout, DeviceType> tdual_int_3d_big;
SPARTA_BIGVIEW_TYPES(int, 3, DeviceType::array_layout, t_dev, int_3d_big)

typedef KKBigDualView<SPARTA_FLOAT, 2, DeviceType::array_layout, DeviceType> tdual_float_2d_big;
SPARTA_BIGVIEW_TYPES(SPARTA_FLOAT, 2, DeviceType::array_layout, t_dev, float_2d_big)

typedef KKBigDualView<F_FLOAT, 2, Kokkos::LayoutRight, DeviceType> tdual_float_2d_lr_big;
SPARTA_BIGVIEW_TYPES(F_FLOAT, 2, Kokkos::LayoutRight, t_dev, float_2d_lr_big)

typedef KKBigDualView<SPARTA_FLOAT, 3, DeviceType::array_layout, DeviceType> tdual_float_3d_big;
SPARTA_BIGVIEW_TYPES(SPARTA_FLOAT, 3, DeviceType::array_layout, t_dev, float_3d_big)

// a column of a 2d view above
#ifdef SPARTA_BIGBIG
typedef KKBigViewStrided<SPARTA_FLOAT, 1, tdual_float_2d_lr_big::t_dev::memory_space>
  t_float_1d_strided_big;
typedef KKBigViewStrided<SPARTA_FLOAT, 1, tdual_float_2d_lr_big::t_dev::memory_space,
  Kokkos::MemoryTraits<Kokkos::Unmanaged>> t_float_1d_strided_big_um;
#else
typedef t_float_1d_strided t_float_1d_strided_big;
typedef t_float_1d_strided_um t_float_1d_strided_big_um;
#endif
};

#ifdef SPARTA_KOKKOS_GPU
template <>
struct ArrayTypes<SPAHostType> {

//Scalar Types

typedef Kokkos::DualView<int, DeviceType::array_layout, DeviceType> tdual_int_scalar;
typedef tdual_int_scalar::t_host t_int_scalar;
typedef tdual_int_scalar::t_host_const t_int_scalar_const;
typedef tdual_int_scalar::t_host_um t_int_scalar_um;
typedef tdual_int_scalar::t_host_const_um t_int_scalar_const_um;

typedef Kokkos::DualView<SPARTA_NS::bigint, DeviceType::array_layout, DeviceType> tdual_bigint_scalar;
typedef tdual_bigint_scalar::t_host t_bigint_scalar;
typedef tdual_bigint_scalar::t_host_const t_bigint_scalar_const;
typedef tdual_bigint_scalar::t_host_um t_bigint_scalar_um;
typedef tdual_bigint_scalar::t_host_const_um t_bigint_scalar_const_um;

typedef Kokkos::DualView<SPARTA_FLOAT, DeviceType::array_layout, DeviceType> tdual_float_scalar;
typedef tdual_float_scalar::t_host t_float_scalar;
typedef tdual_float_scalar::t_host_const t_float_scalar_const;
typedef tdual_float_scalar::t_host_um t_float_scalar_um;
typedef tdual_float_scalar::t_host_const_um t_float_scalar_const_um;

//Generic ArrayTypes
typedef Kokkos::
  DualView<char*, DeviceType::array_layout, DeviceType> tdual_char_1d;
typedef tdual_char_1d::t_host t_char_1d;
typedef tdual_char_1d::t_host_const t_char_1d_const;
typedef tdual_char_1d::t_host_um t_char_1d_um;
typedef tdual_char_1d::t_host_const_um t_char_1d_const_um;
typedef tdual_char_1d::t_host_const_randomread t_char_1d_randomread;

typedef Kokkos::DualView<int*, DeviceType::array_layout, DeviceType> tdual_int_1d;
typedef tdual_int_1d::t_host t_int_1d;
typedef tdual_int_1d::t_host_const t_int_1d_const;
typedef tdual_int_1d::t_host_um t_int_1d_um;
typedef tdual_int_1d::t_host_const_um t_int_1d_const_um;
typedef tdual_int_1d::t_host_const_randomread t_int_1d_randomread;

typedef Kokkos::DualView<SPARTA_NS::bigint*, DeviceType::array_layout, DeviceType> tdual_bigint_1d;
typedef tdual_bigint_1d::t_host t_bigint_1d;
typedef tdual_bigint_1d::t_host_const t_bigint_1d_const;
typedef tdual_bigint_1d::t_host_um t_bigint_1d_um;
typedef tdual_bigint_1d::t_host_const_um t_bigint_1d_const_um;
typedef tdual_bigint_1d::t_host_const_randomread t_bigint_1d_randomread;

typedef Kokkos::DualView<int*[3], DeviceType::array_layout, DeviceType> tdual_int_1d_3;
typedef tdual_int_1d_3::t_host t_int_1d_3;
typedef tdual_int_1d_3::t_host_const t_int_1d_3_const;
typedef tdual_int_1d_3::t_host_um t_int_1d_3_um;
typedef tdual_int_1d_3::t_host_const_um t_int_1d_3_const_um;
typedef tdual_int_1d_3::t_host_const_randomread t_int_1d_3_randomread;

typedef Kokkos::DualView<int**, Kokkos::LayoutRight, DeviceType> tdual_int_2d_lr;
typedef tdual_int_2d_lr::t_host t_int_2d_lr;
typedef tdual_int_2d_lr::t_host_const t_int_2d_const_lr;
typedef tdual_int_2d_lr::t_host_um t_int_2d_um_lr;
typedef tdual_int_2d_lr::t_host_const_um t_int_2d_const_um_lr;
typedef tdual_int_2d_lr::t_host_const_randomread t_int_2d_randomread_lr;

typedef Kokkos::DualView<int**, DeviceType::array_layout, DeviceType> tdual_int_2d;
typedef tdual_int_2d::t_host t_int_2d;
typedef tdual_int_2d::t_host_const t_int_2d_const;
typedef tdual_int_2d::t_host_um t_int_2d_um;
typedef tdual_int_2d::t_host_const_um t_int_2d_const_um;
typedef tdual_int_2d::t_host_const_randomread t_int_2d_randomread;

typedef Kokkos::DualView<SPARTA_NS::cellint*, DeviceType::array_layout, DeviceType> tdual_cellint_1d;
typedef tdual_cellint_1d::t_host t_cellint_1d;
typedef tdual_cellint_1d::t_host_const t_cellint_1d_const;
typedef tdual_cellint_1d::t_host_um t_cellint_1d_um;
typedef tdual_cellint_1d::t_host_const_um t_cellint_1d_const_um;
typedef tdual_cellint_1d::t_host_const_randomread t_cellint_1d_randomread;

typedef Kokkos::DualView<SPARTA_NS::surfint*, DeviceType::array_layout, DeviceType> tdual_surfint_1d;
typedef tdual_surfint_1d::t_host t_surfint_1d;
typedef tdual_surfint_1d::t_host_const t_surfint_1d_const;
typedef tdual_surfint_1d::t_host_um t_surfint_1d_um;
typedef tdual_surfint_1d::t_host_const_um t_surfint_1d_const_um;
typedef tdual_surfint_1d::t_host_const_randomread t_surfint_1d_randomread;

//1d float array
typedef Kokkos::DualView<SPARTA_FLOAT*, DeviceType::array_layout, DeviceType> tdual_float_1d;
typedef tdual_float_1d::t_host t_float_1d;
typedef tdual_float_1d::t_host_const t_float_1d_const;
typedef tdual_float_1d::t_host_um t_float_1d_um;
typedef tdual_float_1d::t_host_const_um t_float_1d_const_um;
typedef tdual_float_1d::t_host_const_randomread t_float_1d_randomread;

//1d float array strided
typedef Kokkos::DualView<SPARTA_FLOAT*, Kokkos::LayoutStride, DeviceType> tdual_float_1d_strided;
typedef tdual_float_1d_strided::t_host t_float_1d_strided;
typedef tdual_float_1d_strided::t_host_um t_float_1d_strided_um;

//1d float array n[3]
typedef Kokkos::DualView<SPARTA_FLOAT*[3], DeviceType::array_layout, DeviceType> tdual_float_1d_3;
typedef tdual_float_1d_3::t_host t_float_1d_3;
typedef tdual_float_1d_3::t_host_const t_float_1d_3_const;
typedef tdual_float_1d_3::t_host_um t_float_1d_3_um;
typedef tdual_float_1d_3::t_host_const_um t_float_1d_3_const_um;
typedef tdual_float_1d_3::t_host_const_randomread t_float_1d_3_randomread;

//2d float array
typedef Kokkos::DualView<SPARTA_FLOAT**, DeviceType::array_layout, DeviceType> tdual_float_2d;
typedef tdual_float_2d::t_host t_float_2d;
typedef tdual_float_2d::t_host_const t_float_2d_const;
typedef tdual_float_2d::t_host_um t_float_2d_um;
typedef tdual_float_2d::t_host_const_um t_float_2d_const_um;
typedef tdual_float_2d::t_host_const_randomread t_float_2d_randomread;

//2d float array LayoutRight
typedef Kokkos::DualView<F_FLOAT**, Kokkos::LayoutRight, DeviceType> tdual_float_2d_lr;
typedef tdual_float_2d_lr::t_host t_float_2d_lr;
typedef tdual_float_2d_lr::t_host_const t_float_2d_lr_const;
typedef tdual_float_2d_lr::t_host_um t_float_2d_lr_um;
typedef tdual_float_2d_lr::t_host_const_um t_float_2d_lr_const_um;
typedef tdual_float_2d_lr::t_host_const_randomread t_float_2d_lr_randomread;

//3d float array
typedef Kokkos::DualView<SPARTA_FLOAT***, DeviceType::array_layout, DeviceType> tdual_float_3d;
typedef tdual_float_3d::t_host t_float_3d;
typedef tdual_float_3d::t_host_const t_float_3d_const;
typedef tdual_float_3d::t_host_um t_float_3d_um;
typedef tdual_float_3d::t_host_const_um t_float_3d_const_um;
typedef tdual_float_3d::t_host_const_randomread t_float_3d_randomread;

// views that can grow beyond 2^31 elements, see KKBigView

typedef KKBigDualView<int, 2, DeviceType::array_layout, DeviceType> tdual_int_2d_big;
SPARTA_BIGVIEW_TYPES(int, 2, DeviceType::array_layout, t_host, int_2d_big)

typedef KKBigDualView<int, 2, Kokkos::LayoutRight, DeviceType> tdual_int_2d_lr_big;
SPARTA_BIGVIEW_TYPES(int, 2, Kokkos::LayoutRight, t_host, int_2d_lr_big)

typedef KKBigDualView<int, 3, DeviceType::array_layout, DeviceType> tdual_int_3d_big;
SPARTA_BIGVIEW_TYPES(int, 3, DeviceType::array_layout, t_host, int_3d_big)

typedef KKBigDualView<SPARTA_FLOAT, 2, DeviceType::array_layout, DeviceType> tdual_float_2d_big;
SPARTA_BIGVIEW_TYPES(SPARTA_FLOAT, 2, DeviceType::array_layout, t_host, float_2d_big)

typedef KKBigDualView<F_FLOAT, 2, Kokkos::LayoutRight, DeviceType> tdual_float_2d_lr_big;
SPARTA_BIGVIEW_TYPES(F_FLOAT, 2, Kokkos::LayoutRight, t_host, float_2d_lr_big)

typedef KKBigDualView<SPARTA_FLOAT, 3, DeviceType::array_layout, DeviceType> tdual_float_3d_big;
SPARTA_BIGVIEW_TYPES(SPARTA_FLOAT, 3, DeviceType::array_layout, t_host, float_3d_big)

// a column of a 2d view above
#ifdef SPARTA_BIGBIG
typedef KKBigViewStrided<SPARTA_FLOAT, 1, tdual_float_2d_lr_big::t_host::memory_space>
  t_float_1d_strided_big;
typedef KKBigViewStrided<SPARTA_FLOAT, 1, tdual_float_2d_lr_big::t_host::memory_space,
  Kokkos::MemoryTraits<Kokkos::Unmanaged>> t_float_1d_strided_big_um;
#else
typedef t_float_1d_strided t_float_1d_strided_big;
typedef t_float_1d_strided_um t_float_1d_strided_big_um;
#endif
};

#endif

template <typename D>
struct Graph {
  using Ints = Kokkos::View<int*, D>;
  Ints offsets;
  Ints at;
  int nedges;
  KOKKOS_INLINE_FUNCTION
  int start(int i) const { return offsets(i); }
  KOKKOS_INLINE_FUNCTION
  int end(int i) const { return offsets(i + 1); }
  KOKKOS_INLINE_FUNCTION
  int count(int i) const { return end(i) - start(i); }
  KOKKOS_INLINE_FUNCTION
  int& get(int i, int j) const { return at(start(i) + j); }
};

// default SPARTA Types
typedef struct ArrayTypes<DeviceType> DAT;
typedef struct ArrayTypes<SPAHostType> HAT;

// custom data types

namespace SPARTA_NS {

  struct struct_tdual_int_1d
  { DAT::tdual_int_1d k_view; };

  struct struct_tdual_float_1d
  { DAT::tdual_float_1d k_view; };

  // custom per-grid, per-particle and per-surf arrays, which can exceed
  //   2^31 entries, see KKBigView
  struct struct_tdual_int_2d
  { DAT::tdual_int_2d_lr_big k_view; };

  struct struct_tdual_float_2d
  { DAT::tdual_float_2d_lr_big k_view; };

  typedef Kokkos::DualView<struct_tdual_int_1d*, DeviceType::array_layout, DeviceType> tdual_struct_tdual_int_1d_1d;
  typedef Kokkos::DualView<struct_tdual_float_1d*, DeviceType::array_layout, DeviceType> tdual_struct_tdual_float_1d_1d;
  typedef Kokkos::DualView<struct_tdual_int_2d*, DeviceType::array_layout, DeviceType> tdual_struct_tdual_int_2d_1d;
  typedef Kokkos::DualView<struct_tdual_float_2d*, DeviceType::array_layout, DeviceType> tdual_struct_tdual_float_2d_1d;
}

#ifndef SPARTA_KOKKOS_FIXED_LISTS

// the per-style device buffers behind the KK_SR_* accessors above, and the two
//   index lists that map a surf react index to a style and to a slot within it.
// blitting a model into a buffer is the same operation, for the same reason, as
//   KKCopy::copy() (kokkos_copy.h:71): on device the model is only read, through
//   KOKKOS_INLINE_FUNCTION members, so its vtable pointer is never used and the
//   Views it carries stay alive in the original that surf->sr holds.  The host
//   lifecycle calls are made on the host half of the same bytes -- a valid
//   object of the class as far as the host is concerned, its vtable pointer
//   copied from a live instance -- and pushed to the device by sr_buf_sync().
// shared here rather than repeated in each of the eight classes that carry
//   these lists, since all eight set them up the same way.

namespace SPARTA_NS {

  template<class T>
  void sr_buf_resize(DAT::tdual_char_1d &k, DAT::t_char_1d &d, int n)
  {
    const size_t need = (size_t) (n > 0 ? n : 1) * sizeof(T);
    if (k.view_device().extent(0) < need) {
      k = DAT::tdual_char_1d("surf_react:models",need);
      d = k.view_device();
    }
  }

  template<class T>
  void sr_buf_blit(DAT::tdual_char_1d &k, int slot, T *obj)
  {
    char *dst = k.view_host().data() + (size_t) slot*sizeof(T);
    memcpy((void*) dst, (const void*) obj, sizeof(T));
    ((T *) dst)->copy = 1;
  }

  inline void sr_buf_sync(DAT::tdual_char_1d &k, DAT::t_char_1d &d)
  {
    if (k.view_device().extent(0) == 0) return;
    k.modify_host();
    k.sync_device();
    d = k.view_device();
  }

  inline void sr_idx_resize(DAT::tdual_int_1d &k, DAT::t_int_1d &d, int n)
  {
    const size_t need = (size_t) (n > 0 ? n : 1);
    if (k.view_device().extent(0) < need) {
      k = DAT::tdual_int_1d("surf_react:index",need);
      d = k.view_device();
    }
  }

  inline void sr_idx_sync(DAT::tdual_int_1d &k, DAT::t_int_1d &d)
  {
    if (k.view_device().extent(0) == 0) return;
    k.modify_host();
    k.sync_device();
    d = k.view_device();
  }
}

#endif

template<class DeviceType, class BufferView, class DualView>
void buffer_view(BufferView &buf, DualView &view,
                 const size_t n0,
                 const size_t n1 = 0,
                 const size_t n2 = 0,
                 const size_t n3 = 0,
                 const size_t n4 = 0,
                 const size_t n5 = 0,
                 const size_t n6 = 0,
                 const size_t n7 = 0) {

  buf = BufferView(
          view.d_view.data(),
          n0,n1,n2,n3,n4,n5,n6,n7);

}

template<class DeviceType>
struct MemsetZeroFunctor {
  typedef DeviceType  execution_space ;
  void* ptr;
  KOKKOS_INLINE_FUNCTION void operator()(const int i) const {
    ((int*)ptr)[i] = 0;
  }
};

#define SPARTA_LAMBDA KOKKOS_LAMBDA
#define SPARTA_CLASS_LAMBDA KOKKOS_CLASS_LAMBDA

namespace SPARTA_NS {
template <typename Device>
Kokkos::View<int*, Device> offset_scan(Kokkos::View<int*, Device> a, int& total);
}

#ifdef SPARTA_KOKKOS_GPU
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__) || defined(__SYCL_DEVICE_ONLY__)
#define SPARTA_KK_DEVICE_COMPILE
#endif
#endif

#endif
