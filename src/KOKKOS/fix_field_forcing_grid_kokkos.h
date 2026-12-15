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

FixStyle(field/forcing/grid/kk,FixFieldForcingGridKokkos)

#else

#ifndef SPARTA_FIX_FIELD_FORCING_GRID_KOKKOS_H
#define SPARTA_FIX_FIELD_FORCING_GRID_KOKKOS_H

#include "fix_field_forcing_grid.h"
#include "kokkos_base.h"
#include "kokkos_type.h"

namespace SPARTA_NS {

struct TagFixFieldForcingGrid{};

// the Fourier coefficients are advanced on the host (a few random numbers
//   per wave vector, identical on every proc), then the per-grid field is
//   evaluated on the device and published in d_array_grid, which
//   UpdateKokkos::field_per_grid() reads

class FixFieldForcingGridKokkos : public FixFieldForcingGrid, public KokkosBase {
 public:
  FixFieldForcingGridKokkos(class SPARTA *, int, char **);
  ~FixFieldForcingGridKokkos() override;
  void grid_changed() override;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagFixFieldForcingGrid, const int&) const;

 private:
  int dim;
  double prd[3],boxlo[3];

  t_cell_1d d_cells;
  DAT::tdual_float_2d_lr_big k_array_grid;

  DAT::t_float_1d_3 d_kvecs;
  DAT::t_float_1d_3 d_prefacN_r;
  DAT::t_float_1d_3 d_prefacN_i;

  void grow_array_grid() override;
  void zero_array_grid() override;
  void evaluate_field() override;
  void evaluate_field_host();
};

}

#endif
#endif
