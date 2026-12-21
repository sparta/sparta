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

#include "math.h"
#include "stdlib.h"
#include "string.h"
#include "compute_eflux_grid_kokkos.h"
#include "particle_kokkos.h"
#include "mixture.h"
#include "grid_kokkos.h"
#include "update.h"
#include "modify.h"
#include "comm.h"
#include "memory_kokkos.h"
#include "error.h"
#include "sparta_masks.h"
#include "kokkos.h"

using namespace SPARTA_NS;

// user keywords

enum{HEATX,HEATY,HEATZ};

// internal accumulators

enum{MASSSUM,MVX,MVY,MVZ,MVXVX,MVYVY,MVZVZ,MVXVY,MVYVZ,MVXVZ,
     MVXVXVX,MVYVYVY,MVZVZVZ,
     MVXVYVY,MVXVZVZ,MVYVXVX,MVYVZVZ,MVZVXVX,MVZVYVY,LASTSIZE};



/* ---------------------------------------------------------------------- */

ComputeEFluxGridKokkos::ComputeEFluxGridKokkos(SPARTA *sparta, int narg, char **arg) :
  ComputeEFluxGrid(sparta, narg, arg)
{
  kokkos_flag = 1;

  k_unique = DAT::tdual_int_1d("compute/eflux/grid:unique",npergroup);
  for (int m = 0; m < npergroup; m++)
    k_unique.view_host()(m) = unique[m];
  k_unique.modify_host();
  k_unique.sync_device();
  d_unique = k_unique.view_device();
}

/* ---------------------------------------------------------------------- */

ComputeEFluxGridKokkos::~ComputeEFluxGridKokkos()
{
  if (copymode) return;

  memoryKK->destroy_kokkos(k_vector_grid,vector_grid);
  memoryKK->destroy_kokkos(k_tally,tally);
  vector_grid = NULL;
  tally = NULL;
}

/* ---------------------------------------------------------------------- */

void ComputeEFluxGridKokkos::compute_per_grid()
{
  if (sparta->kokkos->prewrap) {
    ComputeEFluxGrid::compute_per_grid();
  } else {
    compute_per_grid_kokkos();
    k_tally.modify_device();
    k_tally.sync_host();
  }
}

/* ---------------------------------------------------------------------- */

void ComputeEFluxGridKokkos::compute_per_grid_kokkos()
{
  invoked_per_grid = update->ntimestep;

  ParticleKokkos* particle_kk = (ParticleKokkos*) particle;
  particle_kk->sync(Device,PARTICLE_MASK|SPECIES_MASK);
  d_particles = particle_kk->k_particles.view_device();
  d_species = particle_kk->k_species.view_device();

  GridKokkos* grid_kk = (GridKokkos*) grid;
  d_cellcount = grid_kk->d_cellcount;
  d_plist = grid_kk->d_plist;
  grid_kk->sync(Device,CINFO_MASK);
  d_cinfo = grid_kk->k_cinfo.view_device();

  d_s2g = particle_kk->k_species2group.view_device();
  int nlocal = particle->nlocal;

  // zero all accumulators

  Kokkos::deep_copy(d_tally,0.0);

  // loop over all particles, skip species not in mixture group

  need_dup = sparta->kokkos->need_dup<DeviceType>();
  if (particle_kk->sorted_kk && sparta->kokkos->need_atomics && !sparta->kokkos->atomic_reduction)
    need_dup = 0;

  if (need_dup)
    // KK_SCATTER_INDEX: create_scatter_view() makes a rank-0 ScatterView from
    //   a view with an explicit index type, so convert to the declared type
    dup_tally = decltype(dup_tally)(d_tally);
  else
    // KK_SCATTER_INDEX: create_scatter_view() makes a rank-0 ScatterView from
    //   a view with an explicit index type, so convert to the declared type
    ndup_tally = decltype(ndup_tally)(d_tally);

  copymode = 1;
  if (particle_kk->sorted_kk && sparta->kokkos->need_atomics && !sparta->kokkos->atomic_reduction)
    Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeEFluxGrid_compute_per_grid>(0,nglocal),*this);
  else {
    if (sparta->kokkos->need_atomics)
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeEFluxGrid_compute_per_grid_atomic<1> >(0,nlocal),*this);
    else
      Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeEFluxGrid_compute_per_grid_atomic<0> >(0,nlocal),*this);
  }
  copymode = 0;

  if (need_dup) {
    Kokkos::Experimental::contribute(d_tally, dup_tally);
    dup_tally = {}; // free duplicated memory
  }

  d_particles = t_particle_1d(); // destroy reference to reduce memory use
  d_plist = {}; // destroy reference to reduce memory use

  // the tallies are now current on the device only

  k_tally.modify_device();
}

/* ---------------------------------------------------------------------- */

template<int NEED_ATOMICS>
KOKKOS_INLINE_FUNCTION
void ComputeEFluxGridKokkos::operator()(TagComputeEFluxGrid_compute_per_grid_atomic<NEED_ATOMICS>, const int &i) const {

  // The tally array is duplicated for OpenMP, atomic for GPUs, and neither for Serial

  auto v_tally = ScatterViewHelper<typename NeedDup<NEED_ATOMICS,DeviceType>::value,decltype(dup_tally),decltype(ndup_tally)>::get(dup_tally,ndup_tally);
  auto a_tally = v_tally.template access<typename AtomicDup<NEED_ATOMICS,DeviceType>::value>();

  const int ispecies = d_particles[i].ispecies;
  const int igroup = d_s2g(imix,ispecies);
  if (igroup < 0) return;

  // KK_SCATTER_INDEX: index the ScatterView with 64-bit arithmetic
  const kk_scatter_index icell = d_particles[i].icell;
  if (!(d_cinfo[icell].mask & groupbit)) return;

  const double mass = d_species[ispecies].mass;
  double *v = d_particles[i].v;

  // loop has all possible values particle needs to accumulate
  // subset defined by user values are indexed by accumulate vector

  int k = igroup*npergroup;

  for (int m = 0; m < npergroup; m++) {
    switch (d_unique[m]) {
    case MASSSUM:
      a_tally(icell,k++) += mass;
      break;
    case MVX:
      a_tally(icell,k++) += mass*v[0];
      break;
    case MVY:
      a_tally(icell,k++) += mass*v[1];
      break;
    case MVZ:
      a_tally(icell,k++) += mass*v[2];
      break;
    case MVXVX:
      a_tally(icell,k++) += mass*v[0]*v[0];
      break;
    case MVYVY:
      a_tally(icell,k++) += mass*v[1]*v[1];
      break;
    case MVZVZ:
      a_tally(icell,k++) += mass*v[2]*v[2];
      break;
    case MVXVY:
      a_tally(icell,k++) += mass*v[0]*v[1];
      break;
    case MVYVZ:
      a_tally(icell,k++) += mass*v[1]*v[2];
      break;
    case MVXVZ:
      a_tally(icell,k++) += mass*v[0]*v[2];
      break;
    case MVXVXVX:
      a_tally(icell,k++) += mass*v[0]*v[0]*v[0];
      break;
    case MVYVYVY:
      a_tally(icell,k++) += mass*v[1]*v[1]*v[1];
      break;
    case MVZVZVZ:
      a_tally(icell,k++) += mass*v[2]*v[2]*v[2];
      break;
    case MVXVYVY:
      a_tally(icell,k++) += mass*v[0]*v[1]*v[1];
      break;
    case MVXVZVZ:
      a_tally(icell,k++) += mass*v[0]*v[2]*v[2];
      break;
    case MVYVXVX:
      a_tally(icell,k++) += mass*v[1]*v[0]*v[0];
      break;
    case MVYVZVZ:
      a_tally(icell,k++) += mass*v[1]*v[2]*v[2];
      break;
    case MVZVXVX:
      a_tally(icell,k++) += mass*v[2]*v[0]*v[0];
      break;
    case MVZVYVY:
      a_tally(icell,k++) += mass*v[2]*v[1]*v[1];
      break;
    }
  }
}

KOKKOS_INLINE_FUNCTION
void ComputeEFluxGridKokkos::operator()(TagComputeEFluxGrid_compute_per_grid, const int &icell) const {
  if (!(d_cinfo[icell].mask & groupbit)) return;

  const int np = d_cellcount[icell];

  for (int n = 0; n < np; n++) {

    const int i = d_plist(icell,n);

    const int ispecies = d_particles[i].ispecies;
    const int igroup = d_s2g(imix,ispecies);
    if (igroup < 0) continue;

    const double mass = d_species[ispecies].mass;
    double *v = d_particles[i].v;

    int k = igroup*npergroup;

    for (int m = 0; m < npergroup; m++) {
      switch (d_unique[m]) {
      case MASSSUM:
        d_tally(icell,k++) += mass;
        break;
      case MVX:
        d_tally(icell,k++) += mass*v[0];
        break;
      case MVY:
        d_tally(icell,k++) += mass*v[1];
        break;
      case MVZ:
        d_tally(icell,k++) += mass*v[2];
        break;
      case MVXVX:
        d_tally(icell,k++) += mass*v[0]*v[0];
        break;
      case MVYVY:
        d_tally(icell,k++) += mass*v[1]*v[1];
        break;
      case MVZVZ:
        d_tally(icell,k++) += mass*v[2]*v[2];
        break;
      case MVXVY:
        d_tally(icell,k++) += mass*v[0]*v[1];
        break;
      case MVYVZ:
        d_tally(icell,k++) += mass*v[1]*v[2];
        break;
      case MVXVZ:
        d_tally(icell,k++) += mass*v[0]*v[2];
        break;
      case MVXVXVX:
        d_tally(icell,k++) += mass*v[0]*v[0]*v[0];
        break;
      case MVYVYVY:
        d_tally(icell,k++) += mass*v[1]*v[1]*v[1];
        break;
      case MVZVZVZ:
        d_tally(icell,k++) += mass*v[2]*v[2]*v[2];
        break;
      case MVXVYVY:
        d_tally(icell,k++) += mass*v[0]*v[1]*v[1];
        break;
      case MVXVZVZ:
        d_tally(icell,k++) += mass*v[0]*v[2]*v[2];
        break;
      case MVYVXVX:
        d_tally(icell,k++) += mass*v[1]*v[0]*v[0];
        break;
      case MVYVZVZ:
        d_tally(icell,k++) += mass*v[1]*v[2]*v[2];
        break;
      case MVZVXVX:
        d_tally(icell,k++) += mass*v[2]*v[0]*v[0];
        break;
      case MVZVYVY:
        d_tally(icell,k++) += mass*v[2]*v[1]*v[1];
        break;
      }
    }
  }
}

/* ----------------------------------------------------------------------
   query info about internal tally array for this compute
   index = which column of output (0 for vec, 1 to N for array)
   return # of tally quantities for this index
   also return array = ptr to tally array
   also return cols = ptr to list of columns in tally for this index
------------------------------------------------------------------------- */

int ComputeEFluxGridKokkos::query_tally_grid_kokkos(DAT::t_float_2d_lr_big &d_array)
{
  d_array = d_tally;
  return 0;
}

/* ----------------------------------------------------------------------
   query_tally_grid() of the base class, for host code such as the
     macro grid, with the tallies copied to the host
   compute_per_grid_kokkos() leaves them current on the device only
------------------------------------------------------------------------- */

int ComputeEFluxGridKokkos::query_tally_grid(int index, double **&array,
                                     int *&cols)
{
  k_tally.sync_host();
  return ComputeEFluxGrid::query_tally_grid(index,array,cols);
}

/* ----------------------------------------------------------------------
   post_process_grid() of the base class, for host code such as
     grid-style variables, with the tallies copied to the host when
     the internal tallies are used
   a KOKKOS style may have invoked compute_per_grid_kokkos() instead of
     compute_per_grid(), which leaves them current on the device only
------------------------------------------------------------------------- */

void ComputeEFluxGridKokkos::post_process_grid(int index, int nsample,
                                               double **etally, int *emap,
                                               double *vec, int nstride)
{
  if (!etally) k_tally.sync_host();
  ComputeEFluxGrid::post_process_grid(index,nsample,etally,emap,vec,nstride);
}

/* ----------------------------------------------------------------------
   tally accumulated info to compute final normalized values
   index = which column of output (0 for vec, 1 to N for array)
   for etally = NULL:
     use internal tallied info for single timestep, set nsample = 1
     if onecell = -1, compute values for all grid cells
       store results in vector_grid with nstride = 1 (single col of array_grid)
     if onecell >= 0, compute single value for onecell and return it
   for etaylly = ptr to caller array:
     use external tallied info for many timesteps
     nsample = additional normalization factor used by some values
     emap = list of etally columns to use, # of columns determined by index
     store results in caller's vec, spaced by nstride
   if norm = 0.0, set result to 0.0 directly so do not divide by 0.0
------------------------------------------------------------------------- */

void ComputeEFluxGridKokkos::post_process_grid_kokkos(int index, int nsample,
                         DAT::t_float_2d_lr_big d_etally, int *emap, DAT::t_float_1d_strided_big d_vec)
{
  index--;

  int lo = 0;
  int hi = nglocal;

  if (!d_etally.data()) {
    nsample = 1;
    d_etally = d_tally;
    emap = map[index];
    d_vec = d_vector_grid;
    nstride = 1;
  }

  this->d_etally = d_etally;
  this->d_vec = d_vec;
  this->nsample = nsample;

  // compute normalized final value for each grid cell
  // Vcm = Sum mv / Sum m = (Wx,Wy,Wz)
  // Wi = Sum mVi / M
  // heati = 0.5 * F/V Sum m (Vi - Wi) (V - W)^2
  // (Vi - Wi) (V - W)^2 = (Vi - Wi)
  //                       [ (Vi - Wi)^2 + (V1 - W1)^2 + (V2 - W2)^2 ]
  // i = xyz and 1,2 = xyx indices different than i
  // heati = 3 terms = h+h1+h2 where h2 is same as h1 with V1 replaced by V2
  // h = F/V Sum m (Vi-Wi)^3
  //   (Vi-Wi)^3 = Vi^3 - 3WiVi^2 + 3Wi^2Vi - Wi^3
  //   Sum m (Vi-Wi)^3 = Sum(mVi^3) - 3 Sum(mVi^2) Sum(mVi) / M +
  //                     2 Sum(mVi)^3 / M^2
  // h1 = F/V Sum m (Vi-Wi) (V1-W1)^2
  //   (Vi-Wi) (V1-W1)^2 = ViV1^2 - 2ViV1W1 + ViW1^2 - WiV1^2 + 2V1WiW1 - WiW1^2
  //   3 terms in previous equation combine to 1 term in next equation
  //   Sum m (Vi-Wi) (V1-W1)^2 = Sum(mViV1^2) - 2 Sum(mViV1) Sum(mV1) / M -
  //                             Sum(mVi) Sum(mV1^2) / M +
  //                             2 Sum(mVi) Sum(mV1)^2 / M^2

  GridKokkos* grid_kk = (GridKokkos*) grid;
  grid_kk->sync(Device,CINFO_MASK);
  d_cinfo = grid_kk->k_cinfo.view_device();
  fnum = update->fnum;

  mass = emap[0];
  mv = emap[1];
  mv1 = emap[2];
  mv2 = emap[3];
  mvv = emap[4];
  mv1v1 = emap[5];
  mv2v2 = emap[6];
  mvv1 = emap[7];
  mvv2 = emap[8];
  mvvv = emap[9];
  mvv1v1 = emap[10];
  mvv2v2 = emap[11];

  copymode = 1;
  Kokkos::parallel_for(Kokkos::RangePolicy<DeviceType, TagComputeEFluxGrid_post_process_grid>(lo,hi),*this);
  copymode = 0;
}

/* ---------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void ComputeEFluxGridKokkos::operator()(TagComputeEFluxGrid_post_process_grid, const int &icell) const {
  double h, h1, h2, wt;
  const double summass = d_etally(icell,mass);
  if (summass == 0.0) d_vec[icell] = 0.0;
  else{
    h = d_etally(icell,mvvv) - 3.0*d_etally(icell,mv)*d_etally(icell,mvv)/summass +
      2.0*d_etally(icell,mv)*d_etally(icell,mv)*d_etally(icell,mv)/summass/summass;
    h1 = d_etally(icell,mvv1v1) - 2.0*d_etally(icell,mvv1)*d_etally(icell,mv1)/summass -
      d_etally(icell,mv)*d_etally(icell,mv1v1)/summass +
      2.0*d_etally(icell,mv)*d_etally(icell,mv1)*d_etally(icell,mv1)/summass/summass;
    h2 = d_etally(icell,mvv2v2) - 2.0*d_etally(icell,mvv2)*d_etally(icell,mv2)/summass -
      d_etally(icell,mv)*d_etally(icell,mv2v2)/summass +
      2.0*d_etally(icell,mv)*d_etally(icell,mv2)*d_etally(icell,mv2)/summass/summass;
    wt = 0.5 * fnum * d_cinfo[icell].weight / d_cinfo[icell].volume;
    d_vec[icell] = wt/nsample * (h + h1 + h2);
  }
}

/* ----------------------------------------------------------------------
   reallocate arrays if nglocal has changed
   called by init() and whenever grid changes
------------------------------------------------------------------------- */

void ComputeEFluxGridKokkos::reallocate()
{
  if (grid->nlocal == nglocal) return;

  memoryKK->destroy_kokkos(k_vector_grid,vector_grid);
  memoryKK->destroy_kokkos(k_tally,tally);
  nglocal = grid->nlocal;
  memoryKK->create_kokkos(k_vector_grid,vector_grid,nglocal,"eflux/grid:vector_grid");
  d_vector_grid = k_vector_grid.view_device();
  memoryKK->create_kokkos(k_tally,tally,nglocal,ntotal,"eflux/grid:tally");
  d_tally = k_tally.view_device();
}
