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

#include "math.h"
#include "stdlib.h"
#include "string.h"
#include "fix_field_forcing_grid_kokkos.h"
#include "update.h"
#include "domain.h"
#include "grid_kokkos.h"
#include "input.h"
#include "variable.h"
#include "random_knuth.h"
#include "random_mars.h"
#include "math_const.h"
#include "memory_kokkos.h"
#include "error.h"
#include "sparta_masks.h"

using namespace SPARTA_NS;
using namespace MathConst;

/* ---------------------------------------------------------------------- */

FixFieldForcingGridKokkos::FixFieldForcingGridKokkos(SPARTA *sparta, int narg, char **arg) :
  FixFieldForcingGrid(sparta, narg, arg)
{
  kokkos_flag = 1;
  execution_space = Device;
  datamask_read = EMPTY_MASK;
  datamask_modify = EMPTY_MASK;

  d_kvecs = DAT::t_float_1d_3("field/forcing/grid:kvecs",nkvec);
  auto h_kvecs = Kokkos::create_mirror_view(d_kvecs);
  for (int i = 0; i < nkvec; i++) {
    h_kvecs(i,0) = kvecs[i][0];
    h_kvecs(i,1) = kvecs[i][1];
    h_kvecs(i,2) = kvecs[i][2];
  }
  Kokkos::deep_copy(d_kvecs,h_kvecs);

  d_prefacN_r = DAT::t_float_1d_3("field/forcing/grid:prefacN_r",nkvec);
  d_prefacN_i = DAT::t_float_1d_3("field/forcing/grid:prefacN_i",nkvec);
}

/* ---------------------------------------------------------------------- */

FixFieldForcingGridKokkos::~FixFieldForcingGridKokkos()
{  
  if (copymode) return;

  memoryKK->destroy_kokkos(k_array_grid,array_grid);
}

/* ---------------------------------------------------------------------- */

void FixFieldForcingGridKokkos::init()
{
  // NOTE: this will not persist per-grid field when restarting
  //       if restart does not occur on multiple of field calculation step

  if (grid->nlocal > maxgrid) {
    maxgrid = grid->maxlocal;
    memoryKK->destroy_kokkos(k_array_grid,array_grid);
    memoryKK->grow_kokkos(k_array_grid,array_grid,maxgrid,3,"field/forcing:array_grid");
    d_array_grid = k_array_grid.d_view;
  }
}

/* ---------------------------------------------------------------------- */

void FixFieldForcingGridKokkos::compute_field()
{
  // reallocate array_grid if necessary

  if (grid->nlocal > maxgrid) {
    maxgrid = grid->maxlocal;
    memoryKK->destroy_kokkos(k_array_grid,array_grid);
    memoryKK->grow_kokkos(k_array_grid,array_grid,maxgrid,3,"field/forcing:array_grid");
    d_array_grid = k_array_grid.d_view;
  }

  // loop over kvecs to compute forcing coefficients prefacN_ri

  double dt = (update->ntimestep - laststep) * update->dt;
  laststep = update->ntimestep;

  auto h_prefacN_r = Kokkos::create_mirror_view(d_prefacN_r);
  auto h_prefacN_i = Kokkos::create_mirror_view(d_prefacN_i);

  for (int ik = 0; ik < nkvec; ik++) {
    double kx = kvecs[ik][0];
    double ky = kvecs[ik][1];
    double kz = kvecs[ik][2];
    double ksq = kx*kx + ky*ky + kz*kz;
    double rnxr = random->gaussian();
    double rnyr = random->gaussian();
    double rnzr = random->gaussian();
    double rnxi = random->gaussian();
    double rnyi = random->gaussian();
    double rnzi = random->gaussian();
      
    double fxr = (1.0-dt/tau) * fr_prev[ik][0] + sqrt(2.0*epsilon*dt)/tau * rnxr;
    double fyr = (1.0-dt/tau) * fr_prev[ik][1] + sqrt(2.0*epsilon*dt)/tau * rnyr;
    double fzr = (1.0-dt/tau) * fr_prev[ik][2] + sqrt(2.0*epsilon*dt)/tau * rnzr;
    
    double fxi = (1.0-dt/tau) * fi_prev[ik][0] + sqrt(2.0*epsilon*dt)/tau * rnxi;
    double fyi = (1.0-dt/tau) * fi_prev[ik][1] + sqrt(2.0*epsilon*dt)/tau * rnyi;
    double fzi = (1.0-dt/tau) * fi_prev[ik][2] + sqrt(2.0*epsilon*dt)/tau * rnzi;
    
    double frdotk = fxr*kx + fyr*ky + fzr*kz;
    double fidotk = fxi*kx + fyi*ky + fzi*kz;
    
    // solenoidal projection of real part

    h_prefacN_r(ik,0) = fxr - kx*frdotk/ksq;
    h_prefacN_r(ik,1) = fyr - ky*frdotk/ksq;
    h_prefacN_r(ik,2) = fzr - kz*frdotk/ksq;
    
    // solenoidal projection of imaginary part

    h_prefacN_i(ik,0) = fxi - kx * fidotk / ksq;
    h_prefacN_i(ik,1) = fyi - ky * fidotk / ksq;
    h_prefacN_i(ik,2) = fzi - kz * fidotk / ksq;

    // persist f real/image values from one field invocation to the next

    fr_prev[ik][0] = fxr;
    fr_prev[ik][1] = fyr;
    fr_prev[ik][2] = fzr;
    fi_prev[ik][0] = fxi;
    fi_prev[ik][1] = fyi;
    fi_prev[ik][2] = fzi;
  }

  Kokkos::deep_copy(d_prefacN_r,h_prefacN_r);
  Kokkos::deep_copy(d_prefacN_i,h_prefacN_i);

  // loop over grid cells
  // array_grid = current field at each grid cell center point

  prd[0] = domain->prd[0];
  prd[1] = domain->prd[1];
  prd[2] = domain->prd[2];
  boxlo[0] = domain->boxlo[0];
  boxlo[1] = domain->boxlo[1];
  boxlo[2] = domain->boxlo[2];

  GridKokkos* grid_kk = (GridKokkos*) grid;
  d_cells = grid_kk->k_cells.d_view;
  grid_kk->sync(Device,CELL_MASK);

  k_array_grid.sync_device();

  int nglocal = grid->nlocal;
  dimension = domain->dimension;

  copymode = 1;

  Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagFixFieldForcingGrid>(0,nglocal),*this);

  copymode = 0;

  k_array_grid.modify_device();
  k_array_grid.sync_host(); // could make this more efficient
}

/* ---------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void FixFieldForcingGridKokkos::operator()(TagFixFieldForcingGrid, const int &icell) const {

  // center point of grid cell

  const double xc = 0.5 * (d_cells[icell].lo[0] + d_cells[icell].hi[0]);
  const double yc = 0.5 * (d_cells[icell].lo[1] + d_cells[icell].hi[1]);
  const double zc = 0.5 * (d_cells[icell].lo[2] + d_cells[icell].hi[2]);

  // k xyz c = convert grid center pt to (-PI,PI) within each periodic dim

  const double kxc = (xc - boxlo[0]) / prd[0] * MY_2PI - MY_PI;
  const double kyc = (yc - boxlo[1]) / prd[1] * MY_2PI - MY_PI;
  const double kzc = (zc - boxlo[2]) / prd[2] * MY_2PI - MY_PI;

  // loop over KSpace vectors

  d_array_grid(icell,0) = 0.0;
  d_array_grid(icell,1) = 0.0;
  d_array_grid(icell,2) = 0.0;

  for (int ik = 0; ik < nkvec; ik++) {
    double kdotx = d_kvecs(ik,0)*kxc + d_kvecs(ik,1)*kyc + d_kvecs(ik,2)*kzc;
    double c = cos(kdotx);
    double s = sin(kdotx);
   
    d_array_grid(icell,0) += 2.0 * (d_prefacN_r(ik,0)*c - d_prefacN_i(ik,0)*s);
    d_array_grid(icell,1) += 2.0 * (d_prefacN_r(ik,1)*c - d_prefacN_i(ik,1)*s);
    if (dimension == 3)
      d_array_grid(icell,2) += 2.0 * (d_prefacN_r(ik,2)*c - d_prefacN_i(ik,2)*s);
  }
}
