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

/* ----------------------------------------------------------------------
   Contributing author: Alan Stagg (Sandia)
------------------------------------------------------------------------- */

#include "compute_dt_grid_kokkos.h"
#include "update.h"
#include "grid_kokkos.h"
#include "particle_kokkos.h"
#include "domain.h"
#include "fix.h"
#include "compute.h"
#include "memory.h"
#include "memory_kokkos.h"
#include "error.h"
#include "kokkos.h"
#include "sparta_masks.h"

using namespace SPARTA_NS;

enum{NONE,COMPUTE,FIX};

#define INVOKED_PER_GRID 16
#define BIG 1.0e20

/* ---------------------------------------------------------------------- */

ComputeDtGridKokkos::ComputeDtGridKokkos(SPARTA *sparta, int narg, char **arg) :
  ComputeDtGrid(sparta, narg, arg)
{
  kokkos_flag = 1;
  dimension = domain->dimension;
  boltz = update->boltz;
}

/* ---------------------------------------------------------------------- */

ComputeDtGridKokkos::~ComputeDtGridKokkos()
{
  if (copymode) return;

  memoryKK->destroy_kokkos(k_vector_grid,vector_grid);
  vector_grid = NULL;
}

/* ---------------------------------------------------------------------- */

void ComputeDtGridKokkos::compute_per_grid()
{
  if (sparta->kokkos->prewrap)
    ComputeDtGrid::compute_per_grid();
  else
    compute_per_grid_kokkos();
}

/* ---------------------------------------------------------------------- */

void ComputeDtGridKokkos::compute_per_grid_kokkos()
{
  invoked_per_grid = update->ntimestep;

  if (tau_which == FIX && update->ntimestep % ftau->per_grid_freq)
    error->all(FLERR,"Compute dt/grid tau fix not computed at compatible time");
  if (temp_which == FIX && update->ntimestep % ftemp->per_grid_freq)
    error->all(FLERR,"Compute dt/grid temp fix not computed at compatible time");
  if (usq_which == FIX && update->ntimestep % fusq->per_grid_freq)
    error->all(FLERR,"Compute dt/grid usq fix not computed at compatible time");
  if (vsq_which == FIX && update->ntimestep % fvsq->per_grid_freq)
    error->all(FLERR,"Compute dt/grid vsq fix not computed at compatible time");
  if (wsq_which == FIX && update->ntimestep % fwsq->per_grid_freq)
    error->all(FLERR,"Compute dt/grid wsq fix not computed at compatible time");

  // grab per grid cell tau from compute or fix, invoke compute if needed
  // ditto for temp,us,vsq,wsq
  if (tau_which == COMPUTE) {
    if (!ctau->kokkos_flag || !dynamic_cast<KokkosBase*>(ctau))
      error->all(FLERR,"Cannot (yet) use non-Kokkos computes with compute dt/grid/kk");
    KokkosBase* computeKKBase = dynamic_cast<KokkosBase*>(ctau);
    if (!(ctau->invoked_flag & INVOKED_PER_GRID)) {
      computeKKBase->compute_per_grid_kokkos();
      ctau->invoked_flag |= INVOKED_PER_GRID;
    }
    if (ctau->post_process_grid_flag)
      computeKKBase->post_process_grid_kokkos(tau_index,1,DAT::t_float_2d_lr_big(),NULL,DAT::t_float_1d_strided_big());

    if (tau_index == 0 || ctau->post_process_grid_flag)
      copy_source(d_tau_vector,computeKKBase->d_vector_grid,nglocal);
    else {
      d_array = computeKKBase->d_array_grid;
      copymode = 1;
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeDtGrid_LoadTauVecFromArray>(0,nglocal),*this);
      copymode = 0;
    }
  } else if (tau_which == FIX) {
    if (!ftau->kokkos_flag || !dynamic_cast<KokkosBase*>(ftau))
      error->all(FLERR,"Cannot (yet) use non-Kokkos fixes with compute dt/grid/kk");
    KokkosBase* computeKKBase = dynamic_cast<KokkosBase*>(ftau);
    // a fix keeps its per-grid output between invocations and grid migration
    // can leave it current on the host alone, so ask for the device copy
    if (computeKKBase) computeKKBase->sync_pergrid_device_kokkos();
    if (tau_index == 0)
      d_tau_vector = computeKKBase->d_vector_grid;
    else {
      d_array = computeKKBase->d_array_grid;
      copymode = 1;
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeDtGrid_LoadTauVecFromArray>(0,nglocal),*this);
      copymode = 0;
    }
  }

  if (temp_which == COMPUTE) {
    if (!ctemp->kokkos_flag || !dynamic_cast<KokkosBase*>(ctemp))
      error->all(FLERR,"Cannot (yet) use non-Kokkos computes with compute dt/grid/kk");
    KokkosBase* computeKKBase = dynamic_cast<KokkosBase*>(ctemp);
    if (!(ctemp->invoked_flag & INVOKED_PER_GRID)) {
      computeKKBase->compute_per_grid_kokkos();
      ctemp->invoked_flag |= INVOKED_PER_GRID;
    }
    if (ctemp->post_process_grid_flag)
      computeKKBase->post_process_grid_kokkos(temp_index,1,DAT::t_float_2d_lr_big(),NULL,DAT::t_float_1d_strided_big());

    if (temp_index == 0 || ctemp->post_process_grid_flag)
      copy_source(d_temp_vector,computeKKBase->d_vector_grid,nglocal);
    else {
      d_array = computeKKBase->d_array_grid;
      copymode = 1;
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeDtGrid_LoadTempVecFromArray>(0,nglocal),*this);
      copymode = 0;
    }
  } else if (temp_which == FIX) {
    if (!ftemp->kokkos_flag || !dynamic_cast<KokkosBase*>(ftemp))
      error->all(FLERR,"Cannot (yet) use non-Kokkos fixes with compute dt/grid/kk");
    KokkosBase* computeKKBase = dynamic_cast<KokkosBase*>(ftemp);
    // a fix keeps its per-grid output between invocations and grid migration
    // can leave it current on the host alone, so ask for the device copy
    if (computeKKBase) computeKKBase->sync_pergrid_device_kokkos();
    if (temp_index == 0)
      d_temp_vector = computeKKBase->d_vector_grid;
    else {
      d_array = computeKKBase->d_array_grid;
      copymode = 1;
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeDtGrid_LoadTempVecFromArray>(0,nglocal),*this);
      copymode = 0;
    }
  }

  if (usq_which == COMPUTE) {
    if (!cusq->kokkos_flag || !dynamic_cast<KokkosBase*>(cusq))
      error->all(FLERR,"Cannot (yet) use non-Kokkos computes with compute dt/grid/kk");
    KokkosBase* computeKKBase = dynamic_cast<KokkosBase*>(cusq);
    if (!(cusq->invoked_flag & INVOKED_PER_GRID)) {
      computeKKBase->compute_per_grid_kokkos();
      cusq->invoked_flag |= INVOKED_PER_GRID;
    }
    if (cusq->post_process_grid_flag)
      computeKKBase->post_process_grid_kokkos(usq_index,1,DAT::t_float_2d_lr_big(),NULL,DAT::t_float_1d_strided_big());

    if (usq_index == 0 || cusq->post_process_grid_flag)
      copy_source(d_usq_vector,computeKKBase->d_vector_grid,nglocal);
    else {
      d_array = computeKKBase->d_array_grid;
      copymode = 1;
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeDtGrid_LoadUsqVecFromArray>(0,nglocal),*this);
      copymode = 0;
    }
  } else if (usq_which == FIX) {
    if (!fusq->kokkos_flag || !dynamic_cast<KokkosBase*>(fusq))
      error->all(FLERR,"Cannot (yet) use non-Kokkos fixes with compute dt/grid/kk");
    KokkosBase* computeKKBase = dynamic_cast<KokkosBase*>(fusq);
    // a fix keeps its per-grid output between invocations and grid migration
    // can leave it current on the host alone, so ask for the device copy
    if (computeKKBase) computeKKBase->sync_pergrid_device_kokkos();
    if (usq_index == 0)
      d_usq_vector = computeKKBase->d_vector_grid;
    else {
      d_array = computeKKBase->d_array_grid;
      copymode = 1;
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeDtGrid_LoadUsqVecFromArray>(0,nglocal),*this);
      copymode = 0;
    }
  }

  if (vsq_which == COMPUTE) {
    if (!cvsq->kokkos_flag || !dynamic_cast<KokkosBase*>(cvsq))
      error->all(FLERR,"Cannot (yet) use non-Kokkos computes with compute dt/grid/kk");
    KokkosBase* computeKKBase = dynamic_cast<KokkosBase*>(cvsq);
    if (!(cvsq->invoked_flag & INVOKED_PER_GRID)) {
      computeKKBase->compute_per_grid_kokkos();
      cvsq->invoked_flag |= INVOKED_PER_GRID;
    }
    if (cvsq->post_process_grid_flag)
      computeKKBase->post_process_grid_kokkos(vsq_index,1,DAT::t_float_2d_lr_big(),NULL,DAT::t_float_1d_strided_big());

    if (vsq_index == 0 || cvsq->post_process_grid_flag)
      copy_source(d_vsq_vector,computeKKBase->d_vector_grid,nglocal);
    else {
      d_array = computeKKBase->d_array_grid;
      copymode = 1;
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeDtGrid_LoadVsqVecFromArray>(0,nglocal),*this);
      copymode = 0;
    }
  } else if (vsq_which == FIX) {
    if (!fvsq->kokkos_flag || !dynamic_cast<KokkosBase*>(fvsq))
      error->all(FLERR,"Cannot (yet) use non-Kokkos fixes with compute dt/grid/kk");
    KokkosBase* computeKKBase = dynamic_cast<KokkosBase*>(fvsq);
    // a fix keeps its per-grid output between invocations and grid migration
    // can leave it current on the host alone, so ask for the device copy
    if (computeKKBase) computeKKBase->sync_pergrid_device_kokkos();
    if (vsq_index == 0)
      d_vsq_vector = computeKKBase->d_vector_grid;
    else {
      d_array = computeKKBase->d_array_grid;
      copymode = 1;
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeDtGrid_LoadVsqVecFromArray>(0,nglocal),*this);
      copymode = 0;
    }
  }

  if (wsq_which == COMPUTE) {
    if (!cwsq->kokkos_flag || !dynamic_cast<KokkosBase*>(cwsq))
      error->all(FLERR,"Cannot (yet) use non-Kokkos computes with compute dt/grid/kk");
    KokkosBase* computeKKBase = dynamic_cast<KokkosBase*>(cwsq);
    if (!(cwsq->invoked_flag & INVOKED_PER_GRID)) {
      computeKKBase->compute_per_grid_kokkos();
      cwsq->invoked_flag |= INVOKED_PER_GRID;
    }
    if (cwsq->post_process_grid_flag)
      computeKKBase->post_process_grid_kokkos(wsq_index,1,DAT::t_float_2d_lr_big(),NULL,DAT::t_float_1d_strided_big());

    if (wsq_index == 0 || cwsq->post_process_grid_flag)
      copy_source(d_wsq_vector,computeKKBase->d_vector_grid,nglocal);
    else {
      d_array = computeKKBase->d_array_grid;
      copymode = 1;
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeDtGrid_LoadWsqVecFromArray>(0,nglocal),*this);
      copymode = 0;
    }
  } else if (wsq_which == FIX) {
    if (!fwsq->kokkos_flag || !dynamic_cast<KokkosBase*>(fwsq))
      error->all(FLERR,"Cannot (yet) use non-Kokkos fixes with compute dt/grid/kk");
    KokkosBase* computeKKBase = dynamic_cast<KokkosBase*>(fwsq);
    // a fix keeps its per-grid output between invocations and grid migration
    // can leave it current on the host alone, so ask for the device copy
    if (computeKKBase) computeKKBase->sync_pergrid_device_kokkos();
    if (wsq_index == 0)
      d_wsq_vector = computeKKBase->d_vector_grid;
    else {
      d_array = computeKKBase->d_array_grid;
      copymode = 1;
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeDtGrid_LoadWsqVecFromArray>(0,nglocal),*this);
      copymode = 0;
    }
  }

  // the per-cell particle counts below belong to the last particle sort,
  //   and grid adaptation invalidates it.  this compute is reachable from
  //   fix dt/reset's end_of_step, which runs after fix adapt has changed
  //   the grid and before the next sort, so re-sort if that has happened

  ParticleKokkos* particle_kk = ((ParticleKokkos*)particle);
  if (!particle_kk->sorted_kk) particle_kk->sort_kokkos();

  // calculate per grid cell timestep for cells in group
  GridKokkos* grid_kk = ((GridKokkos*)grid);
  grid_kk->sync(Device,CELL_MASK|CINFO_MASK);
  d_cinfo = grid_kk->k_cinfo.view_device();
  d_cells = grid_kk->k_cells.view_device();
  d_cellcount = grid_kk->d_cellcount;

  copymode = 1;
  Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeDtGrid_ComputePerGrid>(0,nglocal),*this);
  copymode = 0;

  k_vector_grid.modify_device();
  k_vector_grid.sync_host();
}

/* ---------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void ComputeDtGridKokkos::operator()(TagComputeDtGrid_LoadTauVecFromArray, const int &i) const {
  d_tau_vector(i) = d_array(i,tau_index-1);
}

/* ---------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void ComputeDtGridKokkos::operator()(TagComputeDtGrid_LoadTempVecFromArray, const int &i) const {
  d_temp_vector(i) = d_array(i,temp_index-1);
}

/* ---------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void ComputeDtGridKokkos::operator()(TagComputeDtGrid_LoadUsqVecFromArray, const int &i) const {
  d_usq_vector(i) = d_array(i,usq_index-1);
}

/* ---------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void ComputeDtGridKokkos::operator()(TagComputeDtGrid_LoadVsqVecFromArray, const int &i) const {
  d_vsq_vector(i) = d_array(i,vsq_index-1);
}

/* ---------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void ComputeDtGridKokkos::operator()(TagComputeDtGrid_LoadWsqVecFromArray, const int &i) const {
  d_wsq_vector(i) = d_array(i,wsq_index-1);
}

/* ---------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void ComputeDtGridKokkos::operator()(TagComputeDtGrid_ComputePerGrid, const int &i) const {

  d_vector_grid(i) = 0.;

  // exclude cells not in the specified group
  if (!(d_cinfo[i].mask & groupbit)) return;

  // exclude cells that have no particles
  //  (includes split cells and unsplit cells interior to surface objects)
  if (d_cellcount[i] == 0) return;

  // exclude cells with zero mean collision time
  if ( !(d_tau_vector(i) > 0.) ) return;

  // exclude cells with zero temperature
  if ( !(d_temp_vector(i) > 0.) ) return;

  // exclude cells with zero speed
  double speed_squared = 0.;
  if (dimension == 3)
    speed_squared = d_usq_vector(i) + d_vsq_vector(i) + d_wsq_vector(i);
  else
    speed_squared = d_usq_vector(i) + d_vsq_vector(i);
  if ( !(speed_squared > 0.) ) return;

  // cell dt based on mean collision time
  double cell_dt_desired = collision_fraction*d_tau_vector(i);

  // cell size
  double dx = d_cells[i].hi[0] - d_cells[i].lo[0];
  double dy = d_cells[i].hi[1] - d_cells[i].lo[1];
  double dz = d_cells[i].hi[2] - d_cells[i].lo[2];

  // cell dt based on transit time using average velocities
  double dt_candidate;
  double umag = sqrt(d_usq_vector(i));
  if (umag > 0.) {
    dt_candidate = transit_fraction*dx/umag;
    cell_dt_desired = MIN(dt_candidate,cell_dt_desired);
  }
  double vmag = sqrt(d_vsq_vector(i));
  if (vmag > 0.) {
    dt_candidate = transit_fraction*dy/vmag;
    cell_dt_desired = MIN(dt_candidate,cell_dt_desired);
  }
  if (dimension == 3) {
    double wmag = sqrt(d_wsq_vector(i));
    if (wmag > 0.) {
      dt_candidate = transit_fraction*dz/wmag;
      cell_dt_desired = MIN(dt_candidate,cell_dt_desired);
    }
  }

  // cell dt based on transit time using maximum most probable speed
  double vrm_max = sqrt(2.0*boltz * d_temp_vector(i) / min_species_mass);
  dt_candidate = transit_fraction*dx/vrm_max;
  cell_dt_desired = MIN(dt_candidate,cell_dt_desired);
  dt_candidate = transit_fraction*dy/vrm_max;
  cell_dt_desired = MIN(dt_candidate,cell_dt_desired);
  if (dimension == 3) {
    dt_candidate = transit_fraction*dz/vrm_max;
    cell_dt_desired = MIN(dt_candidate,cell_dt_desired);
  }

  d_vector_grid(i) = cell_dt_desired;
}

/* ----------------------------------------------------------------------
   copy the first N cells of a source per-grid vector into DEST
   the source belongs to another compute or fix, which may have grown its
     own view past the current cell count, so the two cannot be deep_copied
     whole.  the non-Kokkos style memcpy's exactly N values
------------------------------------------------------------------------- */

void ComputeDtGridKokkos::copy_source(DAT::t_float_1d d_dst,
                                      DAT::t_float_1d d_src, int n)
{
  if (n <= 0) return;
  auto range = Kokkos::make_pair(0,n);
  auto d_dst_n = Kokkos::subview(d_dst,range);
  auto d_src_n = Kokkos::subview(d_src,range);
  Kokkos::deep_copy(d_dst_n,d_src_n);
}

/* ----------------------------------------------------------------------
   reallocate arrays
------------------------------------------------------------------------- */
void ComputeDtGridKokkos::reallocate()
{
  if (grid->nlocal == nglocal) return;

  nglocal = grid->nlocal;

  memoryKK->destroy_kokkos(k_vector_grid,vector_grid);
  memoryKK->create_kokkos(k_vector_grid,vector_grid,nglocal,"ComputeDtGridKokkos:vector_grid");
  d_vector_grid = k_vector_grid.view_device();

  d_tau_vector = DAT::t_float_1d ("d_tau_vector", nglocal);
  d_temp_vector = DAT::t_float_1d ("d_temp_vector", nglocal);
  d_usq_vector = DAT::t_float_1d ("d_usq_vector", nglocal);
  d_vsq_vector = DAT::t_float_1d ("d_vsq_vector", nglocal);
  d_wsq_vector = DAT::t_float_1d ("d_wsq_vector", nglocal);

  // host arrays are also allocated (freed by ~ComputeDtGrid), since the
  //   host ComputeDtGrid::compute_per_grid() runs while prewrap is set

  memory->destroy(tau);
  memory->destroy(temp);
  memory->destroy(usq);
  memory->destroy(vsq);
  memory->destroy(wsq);
  memory->create(tau,nglocal,"dt/grid:tau");
  memory->create(temp,nglocal,"dt/grid:temp");
  memory->create(usq,nglocal,"dt/grid:usq");
  memory->create(vsq,nglocal,"dt/grid:vsq");
  memory->create(wsq,nglocal,"dt/grid:wsq");
}
