/* ----------------------------------------------------------------------
   SPARTA - Stochastic PArallel Rarefied-gas Time-accurate Analyzer
   http://sparta.sandia.gov
   Steve Plimpton, sjplimp@sandia.gov, Michael Gallis, magalli@sandia.gov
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
#include "kokkos_type.h"
#include "kokkos_base.h"

namespace SPARTA_NS {

struct TagFixFieldForcingGrid{};

class FixFieldForcingGridKokkos : public FixFieldForcingGrid, public KokkosBase {
 public:
  FixFieldForcingGridKokkos(class SPARTA *, int, char **);
  ~FixFieldForcingGridKokkos() override;
  void init() override;
  void compute_field() override;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagFixFieldForcingGrid, const int&) const;

 private:
  int dimension;

  t_cell_1d d_cells;
  DAT::tdual_float_2d_lr k_array_grid;

  DAT::t_float_1d_3 d_kvecs;

  // field invocation values

  DAT::t_float_1d_3 d_prefacN_r;
  DAT::t_float_1d_3 d_prefacN_i;

  double prd[3];
  double boxlo[3];
};

}

#endif
#endif
