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
#include "fix_field_forcing_grid_kokkos.h"
#include "domain.h"
#include "grid_kokkos.h"
#include "kokkos.h"
#include "math_const.h"
#include "memory_kokkos.h"
#include "sparta_masks.h"

using namespace SPARTA_NS;
using namespace MathConst;

/* ---------------------------------------------------------------------- */

FixFieldForcingGridKokkos::FixFieldForcingGridKokkos(SPARTA *sparta,
                                                     int narg, char **arg) :
  FixFieldForcingGrid(sparta, narg, arg)
{
  // this fix reads and writes no particle data
  // it is not invoked through Modify for compute_field() --
  //   UpdateKokkos calls compute_field() directly

  kokkos_flag = 1;
  execution_space = Device;
  datamask_read = EMPTY_MASK;
  datamask_modify = EMPTY_MASK;

  d_kvecs = DAT::t_float_1d_3("field/forcing/grid/kk:kvecs",nkvec);
  auto h_kvecs = Kokkos::create_mirror_view(d_kvecs);
  for (int ik = 0; ik < nkvec; ik++)
    for (int m = 0; m < 3; m++)
      h_kvecs(ik,m) = kvecs[ik][m];
  Kokkos::deep_copy(d_kvecs,h_kvecs);

  d_prefacN_r = DAT::t_float_1d_3("field/forcing/grid/kk:prefacN_r",nkvec);
  d_prefacN_i = DAT::t_float_1d_3("field/forcing/grid/kk:prefacN_i",nkvec);
}

/* ---------------------------------------------------------------------- */

FixFieldForcingGridKokkos::~FixFieldForcingGridKokkos()
{
  if (copymode) return;

  // array_grid points into k_array_grid, so base class must not free it

  memoryKK->destroy_kokkos(k_array_grid,array_grid);
  array_grid = NULL;
}

/* ----------------------------------------------------------------------
   reallocate k_array_grid, with host array_grid pointing into it
     so dumps and other non-Kokkos styles can read it
------------------------------------------------------------------------- */

void FixFieldForcingGridKokkos::grow_array_grid()
{
  maxgrid = grid->maxlocal;
  memoryKK->destroy_kokkos(k_array_grid,array_grid);
  memoryKK->create_kokkos(k_array_grid,array_grid,maxgrid,3,
                          "field/forcing/grid/kk:array_grid");
  d_array_grid = k_array_grid.view_device();
}

/* ---------------------------------------------------------------------- */

void FixFieldForcingGridKokkos::zero_array_grid()
{
  Kokkos::deep_copy(k_array_grid.view_host(),0.0);
  Kokkos::deep_copy(k_array_grid.view_device(),0.0);
  k_array_grid.clear_sync_state();
}

/* ----------------------------------------------------------------------
   evaluate forcing field at center point of every owned grid cell
   on the device, then sync result to host array_grid
------------------------------------------------------------------------- */

void FixFieldForcingGridKokkos::evaluate_field()
{
  if (grid->nlocal > maxgrid) grow_array_grid();

  // before the grid is wrapped for Kokkos (e.g. init() of the first run
  //   after read_restart), its cells are not on the device yet

  if (sparta->kokkos->prewrap) {
    evaluate_field_host();
    return;
  }

  // copy current coefficients to device

  auto h_prefacN_r = Kokkos::create_mirror_view(d_prefacN_r);
  auto h_prefacN_i = Kokkos::create_mirror_view(d_prefacN_i);
  for (int ik = 0; ik < nkvec; ik++)
    for (int m = 0; m < 3; m++) {
      h_prefacN_r(ik,m) = prefacN_r[ik][m];
      h_prefacN_i(ik,m) = prefacN_i[ik][m];
    }
  Kokkos::deep_copy(d_prefacN_r,h_prefacN_r);
  Kokkos::deep_copy(d_prefacN_i,h_prefacN_i);

  for (int m = 0; m < 3; m++) {
    prd[m] = domain->prd[m];
    boxlo[m] = domain->boxlo[m];
  }
  dim = dimension;

  GridKokkos* grid_kk = (GridKokkos*) grid;
  grid_kk->sync(Device,CELL_MASK);
  d_cells = grid_kk->k_cells.view_device();

  const int nglocal = grid->nlocal;

  // every owned row is overwritten, so no need to sync host data first

  k_array_grid.clear_sync_state();

  copymode = 1;
  Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType,TagFixFieldForcingGrid>
                       (0,nglocal),*this);
  copymode = 0;

  d_cells = t_cell_1d();

  // host copy is needed by dumps, computes, and other non-Kokkos readers
  // this is done once every Nfreq steps, not every step

  k_array_grid.modify_device();
  k_array_grid.sync_host();
}

/* ----------------------------------------------------------------------
   grid cells changed (load balance or adaptation)
   called from Grid::notify_changed() while the grid is being rebuilt,
     where the host cell data is current but grid DualView flags are not
     yet final, so do not sync the grid here: evaluate on the host
------------------------------------------------------------------------- */

void FixFieldForcingGridKokkos::grid_changed()
{
  if (grid->nlocal > maxgrid) grow_array_grid();
  evaluate_field_host();
}

/* ----------------------------------------------------------------------
   evaluate field on the host into the host view array_grid points into,
     then copy the result to the device for UpdateKokkos to read
------------------------------------------------------------------------- */

void FixFieldForcingGridKokkos::evaluate_field_host()
{
  k_array_grid.clear_sync_state();
  FixFieldForcingGrid::evaluate_field();
  k_array_grid.modify_host();
  k_array_grid.sync_device();
}

/* ---------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void FixFieldForcingGridKokkos::operator()(TagFixFieldForcingGrid,
                                           const int &icell) const
{
  // center point of grid cell

  const double xc = 0.5 * (d_cells[icell].lo[0] + d_cells[icell].hi[0]);
  const double yc = 0.5 * (d_cells[icell].lo[1] + d_cells[icell].hi[1]);
  const double zc = 0.5 * (d_cells[icell].lo[2] + d_cells[icell].hi[2]);

  // k xyz c = convert grid center pt to (-PI,PI) within each periodic dim

  const double kxc = (xc - boxlo[0]) / prd[0] * MY_2PI - MY_PI;
  const double kyc = (yc - boxlo[1]) / prd[1] * MY_2PI - MY_PI;
  const double kzc = (zc - boxlo[2]) / prd[2] * MY_2PI - MY_PI;

  // loop over wave vectors, same order of operations as host version

  double fx = 0.0;
  double fy = 0.0;
  double fz = 0.0;

  for (int ik = 0; ik < nkvec; ik++) {
    const double kdotx = d_kvecs(ik,0)*kxc + d_kvecs(ik,1)*kyc +
      d_kvecs(ik,2)*kzc;
    const double c = cos(kdotx);
    const double s = sin(kdotx);

    fx += 2.0 * (d_prefacN_r(ik,0)*c - d_prefacN_i(ik,0)*s);
    fy += 2.0 * (d_prefacN_r(ik,1)*c - d_prefacN_i(ik,1)*s);
    if (dim == 3)
      fz += 2.0 * (d_prefacN_r(ik,2)*c - d_prefacN_i(ik,2)*s);
  }

  d_array_grid(icell,0) = fx;
  d_array_grid(icell,1) = fy;
  d_array_grid(icell,2) = fz;
}
