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

#ifdef COMPUTE_CLASS

ComputeStyle(pflux/grid/kk,ComputePFluxGridKokkos)

#else

#ifndef SPARTA_COMPUTE_PFLUX_GRID_KOKKOS_H
#define SPARTA_COMPUTE_PFLUX_GRID_KOKKOS_H

#include "compute_pflux_grid.h"
#include "kokkos_base.h"
#include "kokkos_type.h"
#include "cell_plist_kokkos.h"

namespace SPARTA_NS {

template<int NEED_ATOMICS>
struct TagComputePFluxGrid_compute_per_grid_atomic{};

struct TagComputePFluxGrid_compute_per_grid{};
struct TagComputePFluxGrid_post_process_grid_diag{};
struct TagComputePFluxGrid_post_process_grid_offdiag{};

class ComputePFluxGridKokkos : public ComputePFluxGrid, public KokkosBase {
 public:
  ComputePFluxGridKokkos(class SPARTA *, int, char **);
  ~ComputePFluxGridKokkos();
  void compute_per_grid();
  void compute_per_grid_kokkos();
  int query_tally_grid(int, double **&, int *&) override;
  void post_process_grid(int, int, double **, int *, double *, int) override;
  int query_tally_grid_kokkos(DAT::t_float_2d_lr_big &);
  void post_process_grid_kokkos(int, int, DAT::t_float_2d_lr_big, int *,
                                  DAT::t_float_1d_strided_big);
  void reallocate();

  template<int NEED_ATOMICS>
  KOKKOS_INLINE_FUNCTION
  void operator()(TagComputePFluxGrid_compute_per_grid_atomic<NEED_ATOMICS>, const int&) const;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagComputePFluxGrid_compute_per_grid, const int&) const;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagComputePFluxGrid_post_process_grid_diag, const int&) const;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagComputePFluxGrid_post_process_grid_offdiag, const int&) const;


  DAT::tdual_float_1d k_vector_grid;

 private:
  DAT::tdual_float_2d_lr_big k_tally;
  DAT::t_float_2d_lr_big d_tally;
  int need_dup;
  Kokkos::Experimental::ScatterView<F_FLOAT**, typename DAT::t_float_2d_lr_big::array_layout,DeviceType,typename Kokkos::Experimental::ScatterSum,typename Kokkos::Experimental::ScatterDuplicated> dup_tally;
  Kokkos::Experimental::ScatterView<F_FLOAT**, typename DAT::t_float_2d_lr_big::array_layout,DeviceType,typename Kokkos::Experimental::ScatterSum,typename Kokkos::Experimental::ScatterNonDuplicated> ndup_tally;

  DAT::t_float_2d_lr_big d_etally;
  DAT::t_float_1d_strided_big d_vec;

  t_cinfo_1d d_cinfo;
  t_particle_1d d_particles;
  t_species_1d d_species;
  DAT::t_int_2d d_s2g;

  DAT::t_int_1d d_cellcount;
  CellPList d_plist;

  DAT::tdual_int_1d k_unique;
  DAT::t_int_1d d_unique;

  int nstride,nsample;
  double fnum;

  int mass;
  int mv;
  int mvv;
  int mv1;
  int mv2;
};

}

#endif
#endif

/* ERROR/WARNING messages:

E: Illegal ... command

Self-explanatory.  Check the input script syntax and compare to the
documentation for the command.  You can use -echo screen as a
command-line option when running SPARTA to see the offending line.

E: Compute grid mixture ID does not exist

Self-explanatory.

E: Number of groups in compute grid mixture has changed

This mixture property cannot be changed after this compute command is
issued.

E: Invalid call to ComputeGrid::post_process_grid()

This indicates a coding error.  Please report the issue to the SPARTA
developers.

*/
