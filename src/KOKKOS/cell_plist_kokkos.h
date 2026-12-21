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

#ifndef SPARTA_CELL_PLIST_KOKKOS_H
#define SPARTA_CELL_PLIST_KOKKOS_H

#include "kokkos_type.h"
#include <string>
#include <type_traits>

namespace SPARTA_NS {

// offsets into the slot array: the total # of slots on a rank can exceed
//   2^31 under SPARTA_BIGBIG, see crs_size_type in kokkos_type.h

#ifdef SPARTA_BIGBIG
typedef DAT::t_bigint_1d t_plist_offset_1d;
#else
typedef DAT::t_int_1d t_plist_offset_1d;
#endif

// log2 of the cells per chunk of the dense layout
//   GPU: 32, so a warp of threads, one per cell, reads consecutive addresses
//   host: 1, so a cell's list is contiguous, icell*width + i, as the
//     LayoutRight 2d view it replaced
//   -DSPARTA_PLIST_DENSE_CSHIFT=5 runs the GPU chunking on a host build, so
//     the regression tests can cover it

#ifdef SPARTA_PLIST_DENSE_CSHIFT
constexpr int PLIST_DENSE_CSHIFT = SPARTA_PLIST_DENSE_CSHIFT;
#else
constexpr int PLIST_DENSE_CSHIFT =
  std::is_same<DeviceType::array_layout,Kokkos::LayoutLeft>::value ? 5 : 0;
#endif

// # of slots of a dense list of n cells, width entries each: n padded to
//   whole chunks.  the offsets are crs_size_type, 32-bit except under
//   SPARTA_BIGBIG, so in the default build a dense list must hold at most
//   2^31-1 slots; the callers stop with DENSE_PLIST_ERROR rather than let
//   its offsets wrap

inline bigint dense_slots(bigint n, bigint width)
{
  const bigint csize = bigint(1) << PLIST_DENSE_CSHIFT;
  return ((n + csize - 1) / csize) * csize * width;
}

inline bool dense_fits(bigint n)
{
#ifdef SPARTA_BIGBIG
  (void) n;
  return true;
#else
  return n <= MAXSMALLINT;
#endif
}

#define DENSE_PLIST_ERROR "Per-processor particle list or collision scratch " \
  "in the dense layout needs more than 2^31 entries; use package kokkos " \
  "plist flat or sliced, or build with -DSPARTA_BIGBIG"

/* ----------------------------------------------------------------------
   per-cell particle list, and per-cell scratch shaped like it

   cells are grouped in chunks of C = 1 << cshift consecutive cells, chunk b
     owns slots [offset(b), offset(b+1)), padded to the fullest cell in the
     chunk.  entry i of the cell in lane l of the chunk is at
     offset(b) + i*C + l, so a warp of C threads, one per cell, reads C
     consecutive addresses

   layouts, chosen at run time by "package kokkos plist dense|flat|sliced"

   dense  = every cell the same width, the largest per-cell count plus
     padding, C = 1 << PLIST_DENSE_CSHIFT.  every cell pays for the fullest
     one, so memory scales as ncell*width, which grid refinement can drive
     far past the particle count
   flat   = each chunk only as wide as its fullest cell.  memory scales with
     the particle count.  C = 1 is CSR (plist flat), C = 32 is sliced
     ELLPACK (plist sliced)

   every layout is addressed through the offsets, so the accessors do not
   branch on the layout, and the offsets are always valid
------------------------------------------------------------------------- */

struct CellPList {
  DAT::t_int_1d d_flat;     // nslot entries
  t_plist_offset_1d d_offset;  // nchunk+1 entries
  int flat;                 // 0 = dense, 1 = flat, sets the host's growth policy
  int cshift;               // chunk size C = 1 << cshift
  int ncell;                // # of cells laid out by d_offset
  int width;                // dense: entries per cell, 0 if flat
  int nchunk;               // # of chunks
  crs_size_type nslot;      // offset(nchunk), < 0 if it does not fit
  int pad;                  // flat: fixed slack per cell, raised on overflow

  CellPList() : flat(0), cshift(0), ncell(0), width(0), nchunk(0), nslot(0),
    pad(0) {}

  KOKKOS_INLINE_FUNCTION
  int& operator()(const int icell, const int i) const {
    const int b = icell >> cshift;
    const int lane = icell & ((1 << cshift) - 1);
    return d_flat(size_t(d_offset(b)) + (size_t(i) << cshift) + lane);
  }

  // # of entries cell icell can hold

  KOKKOS_INLINE_FUNCTION
  int capacity(const int icell) const {
    const int b = icell >> cshift;
    return int((d_offset(b+1) - d_offset(b)) >> cshift);
  }

  // dense layout: (re)allocate, contents not preserved
  void realloc_dense(int n, int w);

  // dense layout: grow, contents preserved
  void grow_dense(int n, int w);

  // flat layout: lay out n cells in chunks of 1 << cshift_in cells from
  //   per-cell counts, capacity = count + ceil(count*(extra-1)) + pad,
  //   maximized over the chunk, contents not preserved
  void build_flat(DAT::t_int_1d d_count, int n, double extra, int cshift_in);

  // flat layout: re-lay out with a larger pad, preserving the first
  //   count entries of every cell
  void regrow_flat(DAT::t_int_1d d_count, double extra, int newpad);

  void deep_copy_from(const CellPList &);
  CellPList clone(const char *) const;
  void clear();
  double memory_usage() const;
};

// d_offset(b) = b * C * width for nchunk+1 chunks, the offsets of a dense list

t_plist_offset_1d dense_offsets(int nchunk, int width, int cshift,
                                const char *name);

/* ----------------------------------------------------------------------
   per-cell, per-slot scratch with the shape of a CellPList
   each cell owns capacity(icell) + extra slots, same chunking, so chunk b
     starts extra*C*b slots past the plist offset
   dense_width >= 0, dense plist only: every cell holds dense_width slots,
     whatever the plist width, over offsets of its own (ambipolar elist)
   resize_like() reallocates only to grow, contents are not preserved
------------------------------------------------------------------------- */

template <class T>
struct CellSlots {
  typedef Kokkos::View<T*, DeviceType> t_flat;

  t_flat d_flat;
  t_plist_offset_1d d_offset;
  int cshift;
  int extra;
  int width;                // own dense offsets: entries per cell, else 0
  int nchunk;               // own dense offsets: # of chunks, else 0
  int own_cshift;           // own dense offsets: their cshift, else -1

  CellSlots() : cshift(0), extra(0), width(0), nchunk(0), own_cshift(-1) {}

  KOKKOS_INLINE_FUNCTION
  T& operator()(const int icell, const int i) const {
    const int b = icell >> cshift;
    const int lane = icell & ((1 << cshift) - 1);
    return d_flat(size_t(d_offset(b)) + ((size_t(b)*extra + i) << cshift) + lane);
  }

  KOKKOS_INLINE_FUNCTION
  int capacity(const int icell) const {
    const int b = icell >> cshift;
    return int((d_offset(b+1) - d_offset(b)) >> cshift) + extra;
  }

  void resize_like(const CellPList &plist, int n, const char *name,
                   int extra_in = 0, int dense_width = -1) {
    cshift = plist.cshift;
    size_t nn;
    if (!plist.flat && dense_width >= 0) {
      const int nchunk_in = (n + (1 << cshift) - 1) >> cshift;
      if (own_cshift != cshift || width < dense_width || nchunk < nchunk_in) {
        width = dense_width;
        nchunk = nchunk_in;
        own_cshift = cshift;
        d_offset = t_plist_offset_1d();
        d_offset = dense_offsets(nchunk,width,cshift,"collide:dense_offset");
      }
      extra = 0;
      nn = (size_t(nchunk)*width) << cshift;
    } else {
      width = nchunk = 0;
      own_cshift = -1;
      d_offset = plist.d_offset;
      extra = extra_in;
      nn = size_t(plist.nslot) + (size_t(plist.nchunk)*extra_in << plist.cshift);
    }
    if (d_flat.extent(0) < nn) {
      d_flat = t_flat();
      d_flat = t_flat(Kokkos::view_alloc(std::string(name),Kokkos::WithoutInitializing),nn);
    }
  }

  void clear() {
    d_flat = t_flat(); d_offset = t_plist_offset_1d();
    width = nchunk = 0;
    own_cshift = -1;
  }

  double memory_usage() const { return d_flat.span()*sizeof(T); }
};

/* ----------------------------------------------------------------------
   two ints per slot, indexed (icell, i, 0|1)
------------------------------------------------------------------------- */

struct CellSlots2 {
  CellSlots<int> a,b;

  KOKKOS_INLINE_FUNCTION
  int& operator()(const int icell, const int i, const int c) const {
    return c ? b(icell,i) : a(icell,i);
  }

  void resize_like(const CellPList &plist, int n, const char *name) {
    a.resize_like(plist,n,name);
    b.resize_like(plist,n,name);
  }

  void clear() { a.clear(); b.clear(); }
  double memory_usage() const { return a.memory_usage() + b.memory_usage(); }
};

/* ----------------------------------------------------------------------
   per-cell, per-group, per-slot scratch (collision group lists)
   chunk b owns ngroup regions of its plist region size each, starting at
     ngroup*offset(b)
------------------------------------------------------------------------- */

struct CellGroupSlots {
  typedef Kokkos::View<int*, DeviceType> t_flat;

  t_flat d_flat;
  t_plist_offset_1d d_offset;
  int cshift;
  int ngroup;

  CellGroupSlots() : cshift(0), ngroup(0) {}

  // chunk b holds ngroup regions of width_b slots per lane

  KOKKOS_INLINE_FUNCTION
  int& operator()(const int icell, const int igroup, const int k) const {
    const int b = icell >> cshift;
    const int lane = icell & ((1 << cshift) - 1);
    const crs_size_type o = d_offset(b);
    const int w = int((d_offset(b+1) - o) >> cshift);
    return d_flat(size_t(ngroup)*o + ((size_t(igroup)*w + k) << cshift) + lane);
  }

  void resize_like(const CellPList &plist, int /*n*/, int ngroup_in,
                   const char *name) {
    ngroup = ngroup_in;
    d_offset = plist.d_offset;
    cshift = plist.cshift;
    const size_t nn = size_t(plist.nslot)*ngroup;
    if (d_flat.extent(0) < nn) {
      d_flat = t_flat();
      d_flat = t_flat(Kokkos::view_alloc(std::string(name),Kokkos::WithoutInitializing),nn);
    }
  }

  void clear() { d_flat = t_flat(); d_offset = t_plist_offset_1d(); }

  double memory_usage() const {
    return d_flat.span()*sizeof(int);
  }
};

}

#endif
