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

ComputeStyle(tvib/grid/kk,ComputeTvibGridKokkos)

#else

#ifndef SPARTA_COMPUTE_TVIB_GRID_KOKKOS_H
#define SPARTA_COMPUTE_TVIB_GRID_KOKKOS_H

#include "compute_tvib_grid.h"
#include "kokkos_base.h"
#include "kokkos_type.h"
#include "cell_plist_kokkos.h"
#include "particle_kokkos.h"

namespace SPARTA_NS {

template<int NEED_ATOMICS>
struct TagComputeTvibGrid_compute_per_grid_atomic{};
struct TagComputeTvibGrid_compute_per_grid{};
struct TagComputeTvibGrid_post_process_grid{};

class ComputeTvibGridKokkos : public ComputeTvibGrid, public KokkosBase {
 public:
  ComputeTvibGridKokkos(class SPARTA *, int, char **);
  ~ComputeTvibGridKokkos();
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
  void operator()(TagComputeTvibGrid_compute_per_grid_atomic<NEED_ATOMICS>, const int&) const;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagComputeTvibGrid_compute_per_grid, const int&) const;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagComputeTvibGrid_post_process_grid, const int&) const;

  DAT::tdual_float_1d k_vector_grid;

 private:
  int nstride,count,evib,nsp,imode,index;
  double boltz;

  DAT::tdual_float_2d_lr_big k_tally;
  DAT::t_float_2d_lr_big d_tally;

  int need_dup;
  Kokkos::Experimental::ScatterView<F_FLOAT**, typename DAT::t_float_2d_lr_big::array_layout,DeviceType,Kokkos::Experimental::ScatterSum,Kokkos::Experimental::ScatterDuplicated> dup_tally;
  Kokkos::Experimental::ScatterView<F_FLOAT**, typename DAT::t_float_2d_lr_big::array_layout,DeviceType,Kokkos::Experimental::ScatterSum,Kokkos::Experimental::ScatterNonDuplicated> ndup_tally;

  DAT::t_float_2d_lr_big d_etally;
  DAT::t_float_1d_strided_big d_vec;

  t_cinfo_1d d_cinfo;
  t_particle_1d d_particles;
  t_species_1d d_species;
  DAT::t_int_2d d_s2g;

  DAT::t_int_1d d_cellcount;
  CellPList d_plist;


  DAT::t_int_2d d_groupspecies;

  DAT::tdual_int_1d k_s2t;
  DAT::tdual_int_2d k_s2t_mode;

  DAT::t_int_1d d_s2t;
  DAT::t_int_2d d_s2t_mode;

  DAT::t_int_1d d_ewhich;
  tdual_struct_tdual_int_2d_1d k_eiarray;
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

E: Number of groups in compute tvib/grid mixture has changed

This mixture property cannot be changed after this compute command is
issued.

E: Number of species in compute tvib/grid mixture has changed

This mixture property cannot be changed after this compute command is
issued.

*/
