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
#include "string.h"
#include "surf_react_adsorb_kokkos.h"
#include "input.h"
#include "update.h"
#include "collide.h"
#include "surf.h"
#include "surf_kokkos.h"
#include "surf_collide.h"
#include "random_knuth.h"
#include "comm.h"
#include "domain.h"
#include "particle.h"
#include "error.h"
#include "particle_kokkos.h"
#include "kokkos.h"
#include "sparta_masks.h"

using namespace SPARTA_NS;

// cmodel coeff/flag counts (must match SurfReactAdsorb::readfile_gs)

static void cmodel_sizes(int model, int &nc, int &nf)
{
  nc = nf = 0;
  switch (model) {
  case SRA_KK::SPECULAR:  nf = 1; break;
  case SRA_KK::DIFFUSE:   nc = 2; break;
  case SRA_KK::CLL:       nc = 6; nf = 1; break;
  case SRA_KK::TD:        nc = 8; nf = 3; break;
  case SRA_KK::IMPULSIVE: nc = 11; nf = 4; break;
  }
}

/* ---------------------------------------------------------------------- */

SurfReactAdsorbKokkos::SurfReactAdsorbKokkos(SPARTA *sparta, int narg, char **arg) :
  SurfReactAdsorb(sparta,narg,arg),
  rand_pool(12345 + comm->me
#ifdef SPARTA_KOKKOS_EXACT
            , sparta
#endif
            )
{
  kokkosable = 1;

  k_nsingle = DAT::tdual_int_scalar("surf_react_adsorb:nsingle");
  d_nsingle = k_nsingle.view_device();
  h_nsingle = k_nsingle.view_host();

  k_tally_single = DAT::tdual_bigint_1d("surf_react_adsorb:tally_single",nlist_gs);
  d_tally_single = k_tally_single.view_device();
  h_tally_single = k_tally_single.view_host();

  // allocate the backup() snapshots on the real class instance: backup() is
  //  only invoked on a blitted/KKCopy image of this class, so anything
  //  allocated there would be orphaned by the next copy of the original over it
  //  (the per-slot backups are sized in alloc_state_kokkos())

  d_nsingle_backup = DAT::t_int_scalar("surf_react_adsorb:nsingle_backup");
  d_tally_single_backup =
    DAT::t_bigint_1d("surf_react_adsorb:tally_single_backup",nlist_gs);

  random_backup = NULL;
#ifdef SPARTA_KOKKOS_EXACT
  random_backup = new RanKnuth(12345 + comm->me);
#endif

  for (int i = 0; i < SRA_KK_MAXMODELS; i++) {
    cmodel_pool[i] = NULL;
    cmodel_random_backup[i] = NULL;
  }
}

SurfReactAdsorbKokkos::SurfReactAdsorbKokkos(SPARTA *sparta) :
  SurfReactAdsorb(sparta),
  rand_pool(12345
#ifdef SPARTA_KOKKOS_EXACT
            , sparta
#endif
            )
{
  copy = 1;
}

/* ---------------------------------------------------------------------- */

SurfReactAdsorbKokkos::~SurfReactAdsorbKokkos()
{
  if (copy) return;

#ifdef SPARTA_KOKKOS_EXACT
  rand_pool.destroy();
  if (random_backup) delete random_backup;
  for (int i = 0; i < SRA_KK_MAXMODELS; i++) {
    if (cmodel_pool[i]) { cmodel_pool[i]->destroy(); delete cmodel_pool[i]; }
    if (cmodel_random_backup[i]) delete cmodel_random_backup[i];
  }
#endif
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::init()
{
  SurfReactAdsorb::init();

  // SurfReactAdsorb::init()/init_surf() populate the per-surf custom arrays
  //   (area, weight, tau) on the host through surf->edvec
  //   (surf_react_adsorb.cpp:551-552, :460-461, :531).  That is a one-time
  //   setup write and nothing claims it, so the first sync(Device,CUSTOM_MASK)
  //   copies nothing and the device starts from whatever add_custom() left --
  //   reported by the watch detector as "surf:dvector ... the device keeps
  //   stale data" at element 0.

  ((SurfKokkos *) surf)->modify(Host,CUSTOM_MASK);

  Kokkos::deep_copy(d_nsingle,0);
  Kokkos::deep_copy(d_tally_single,0);

  init_reactions_gs_kokkos();
  init_cmodels_kokkos();

#ifndef SPARTA_KOKKOS_EXACT
  rand_pool = decltype(rand_pool)(kokkos_rand_pool_seed(random,comm->me));
#else
  rand_pool.init(random);
#endif
}

/* ----------------------------------------------------------------------
   flatten per-reaction cmodel coeffs/flags and build one RNG pool per
   cmodel type, each wrapping that cmodel's RanKnuth so the device scatter
   matches the host SurfCollide::wrapper bit-for-bit (EXACT serial)
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   SurfReactAdsorb::grid_changed() re-spreads the per-surf custom values to
     the local lines/tris on the host (surf_react_adsorb.cpp:1262-1266).  Like
     init(), nothing claims that write, so the following
     sync(Device,CUSTOM_MASK) copies nothing and the device keeps the values
     from before the grid changed.  Reported by the watch detector as
     "surf/spread:edarray_local_array ... the device keeps stale data" on the
     three ps and gs_ps adsorb decks.
------------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::grid_changed()
{
  // the base resets the flags of particles desorbed on this step on the
  //   host; the callers (fix balance/adapt and the balance_grid and
  //   adapt_grid commands) already work on host particles, the sync and
  //   modify make sure the device sees the reset

  ParticleKokkos* particle_kk = (ParticleKokkos*) particle;
  const int resetflag = (mode == SRA_KK::SURF && distributed && psflag);
  if (resetflag) particle_kk->sync(Host,PARTICLE_MASK);

  SurfReactAdsorb::grid_changed();
  ((SurfKokkos *) surf)->modify(Host,CUSTOM_MASK);
  if (resetflag) particle_kk->modify(Host,PARTICLE_MASK);

  // SURF mode + distributed surfs: the base re-created species_delta/mark at
  //   the new nlocal+nghost (zeroed); resize + zero the device per-slot views
  //   to match (also forces a host->device state push in pre_react())

  if (mode == SRA_KK::SURF && distributed) alloc_state_kokkos(1);
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::init_cmodels_kokkos()
{
  int nr = MAX(nlist_gs,1);
  d_cmip_coeffs = DAT::t_float_2d("sra:cmip_coeffs",nr,SRA_KK_MAXCMCOEFF);
  d_cmjp_coeffs = DAT::t_float_2d("sra:cmjp_coeffs",nr,SRA_KK_MAXCMCOEFF);
  d_cmip_flags = DAT::t_int_2d("sra:cmip_flags",nr,SRA_KK_MAXCMFLAG);
  d_cmjp_flags = DAT::t_int_2d("sra:cmjp_flags",nr,SRA_KK_MAXCMFLAG);

  auto h_cmip_coeffs = Kokkos::create_mirror_view(d_cmip_coeffs);
  auto h_cmjp_coeffs = Kokkos::create_mirror_view(d_cmjp_coeffs);
  auto h_cmip_flags = Kokkos::create_mirror_view(d_cmip_flags);
  auto h_cmjp_flags = Kokkos::create_mirror_view(d_cmjp_flags);

  for (int i = 0; i < nlist_gs; i++) {
    OneReaction_GS *r = &rlist_gs[i];
    int nc,nf;
    cmodel_sizes(r->cmodel_ip,nc,nf);
    for (int k = 0; k < nc; k++) h_cmip_coeffs(i,k) = r->cmodel_ip_coeffs[k];
    for (int k = 0; k < nf; k++) h_cmip_flags(i,k) = r->cmodel_ip_flags[k];
    cmodel_sizes(r->cmodel_jp,nc,nf);
    for (int k = 0; k < nc; k++) h_cmjp_coeffs(i,k) = r->cmodel_jp_coeffs[k];
    for (int k = 0; k < nf; k++) h_cmjp_flags(i,k) = r->cmodel_jp_flags[k];
  }

  Kokkos::deep_copy(d_cmip_coeffs,h_cmip_coeffs);
  Kokkos::deep_copy(d_cmjp_coeffs,h_cmjp_coeffs);
  Kokkos::deep_copy(d_cmip_flags,h_cmip_flags);
  Kokkos::deep_copy(d_cmjp_flags,h_cmjp_flags);

#ifdef SPARTA_KOKKOS_EXACT
  for (int idx = 0; idx < SRA_KK_MAXMODELS; idx++) {
    if (cmodel_pool[idx]) continue;
    if (!cmodels[idx]) continue;
    RanKnuth *cmrand = cmodels[idx]->random;
    if (!cmrand) continue;     // e.g. specular has no RNG
    cmodel_pool[idx] = new RandPoolWrap(12345,sparta);
    cmodel_pool[idx]->init(cmrand);
    if (!cmodel_random_backup[idx])
      cmodel_random_backup[idx] = new RanKnuth(12345 + comm->me);
  }
#endif
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::init_reactions_gs_kokkos()
{
  int nspecies = particle->nspecies;

  // per-species reaction lists

  int nmax = 0;
  d_reactions_n = DAT::t_int_1d("surf_react_adsorb:reactions_n",nspecies);
  auto h_reactions_n = Kokkos::create_mirror_view(d_reactions_n);
  for (int i = 0; i < nspecies; i++) {
    int n = gsflag ? reactions_gs[i].n : 0;   // PS-only: no GS reactions
    h_reactions_n(i) = n;
    nmax = MAX(nmax,n);
  }

  // scratch for the per-reaction probability list react_kokkos() builds, in
  //   whichever of the two representations this build selected (see the
  //   SRA_KK_MAXPERSPECIES comment in the header)

#ifdef SPARTA_KOKKOS_FIXED_LISTS
  if (nmax > SRA_KK_MAXPERSPECIES)
    error->all(FLERR,"Too many Kokkos surf_react adsorb reactions per species");
#else

  // one row per concurrent thread, claimed by prob_token.acquire() for the
  //   duration of a react_kokkos() call.  prob_token.size() is the upper bound
  //   acquire() can return: max_hardware_threads() on a host backend, but
  //   maxThreadsPerMultiProcessor*multiProcessorCount on a GPU, so this
  //   allocation is measured in tens of MB there, not in KB.  MAX(nmax,1)
  //   keeps the view non-null for a PS-only run (no GS reactions, so
  //   react_kokkos() returns before it indexes a row)

  d_prob = Kokkos::View<double**,DeviceType>("sra:prob",
                                             prob_token.size(),MAX(nmax,1));
#endif

  d_list = DAT::t_int_2d("surf_react_adsorb:list",nspecies,MAX(nmax,1));
  auto h_list = Kokkos::create_mirror_view(d_list);
  if (gsflag)
   for (int i = 0; i < nspecies; i++)
    for (int j = 0; j < reactions_gs[i].n; j++)
      h_list(i,j) = reactions_gs[i].list[j];

  // flattened per-reaction tables

  int nr = MAX(nlist_gs,1);
  d_type = DAT::t_int_1d("sra:type",nr);
  d_style = DAT::t_int_1d("sra:style",nr);
  d_kreact = DAT::t_float_1d("sra:kreact",nr);
  d_kisliuk_flag = DAT::t_int_1d("sra:kflag",nr);
  d_kisliuk = DAT::t_float_2d("sra:kisliuk",nr,3);
  d_energy_flag = DAT::t_int_1d("sra:eflag",nr);
  d_energy = DAT::t_float_2d("sra:energy",nr,2);
  d_coeff = DAT::t_float_2d("sra:coeff",nr,SRA_KK_MAXCOEFF);
  d_nreactant = DAT::t_int_1d("sra:nreactant",nr);
  d_nproduct = DAT::t_int_1d("sra:nproduct",nr);
  d_nprod_g = DAT::t_int_1d("sra:nprod_g",nr);
  d_nprod_g_tot = DAT::t_int_1d("sra:nprod_g_tot",nr);
  d_cmodel_ip = DAT::t_int_1d("sra:cmodel_ip",nr);
  d_cmodel_jp = DAT::t_int_1d("sra:cmodel_jp",nr);
  d_rstate = DAT::t_int_2d("sra:rstate",nr,SRA_KK_MAXREACTANT);
  d_rpart = DAT::t_int_2d("sra:rpart",nr,SRA_KK_MAXREACTANT);
  d_rstoich = DAT::t_int_2d("sra:rstoich",nr,SRA_KK_MAXREACTANT);
  d_rad = DAT::t_int_2d("sra:rad",nr,SRA_KK_MAXREACTANT);
  d_pstate = DAT::t_int_2d("sra:pstate",nr,SRA_KK_MAXPRODUCT);
  d_ppart = DAT::t_int_2d("sra:ppart",nr,SRA_KK_MAXPRODUCT);
  d_pstoich = DAT::t_int_2d("sra:pstoich",nr,SRA_KK_MAXPRODUCT);
  d_pad = DAT::t_int_2d("sra:pad",nr,SRA_KK_MAXPRODUCT);
  d_products = DAT::t_int_2d("sra:products",nr,SRA_KK_MAXPRODUCT);

  auto h_type = Kokkos::create_mirror_view(d_type);
  auto h_style = Kokkos::create_mirror_view(d_style);
  auto h_kreact = Kokkos::create_mirror_view(d_kreact);
  auto h_kflag = Kokkos::create_mirror_view(d_kisliuk_flag);
  auto h_kisliuk = Kokkos::create_mirror_view(d_kisliuk);
  auto h_eflag = Kokkos::create_mirror_view(d_energy_flag);
  auto h_energy = Kokkos::create_mirror_view(d_energy);
  auto h_coeff = Kokkos::create_mirror_view(d_coeff);
  auto h_nreactant = Kokkos::create_mirror_view(d_nreactant);
  auto h_nproduct = Kokkos::create_mirror_view(d_nproduct);
  auto h_nprod_g = Kokkos::create_mirror_view(d_nprod_g);
  auto h_nprod_g_tot = Kokkos::create_mirror_view(d_nprod_g_tot);
  auto h_cmodel_ip = Kokkos::create_mirror_view(d_cmodel_ip);
  auto h_cmodel_jp = Kokkos::create_mirror_view(d_cmodel_jp);
  auto h_rstate = Kokkos::create_mirror_view(d_rstate);
  auto h_rpart = Kokkos::create_mirror_view(d_rpart);
  auto h_rstoich = Kokkos::create_mirror_view(d_rstoich);
  auto h_rad = Kokkos::create_mirror_view(d_rad);
  auto h_pstate = Kokkos::create_mirror_view(d_pstate);
  auto h_ppart = Kokkos::create_mirror_view(d_ppart);
  auto h_pstoich = Kokkos::create_mirror_view(d_pstoich);
  auto h_pad = Kokkos::create_mirror_view(d_pad);
  auto h_products = Kokkos::create_mirror_view(d_products);

  for (int i = 0; i < nlist_gs; i++) {
    OneReaction_GS *r = &rlist_gs[i];
    h_type(i) = r->type;
    h_style(i) = r->style;
    h_kreact(i) = r->k_react;
    h_kflag(i) = r->kisliuk_flag;
    for (int k = 0; k < 3; k++) h_kisliuk(i,k) = r->kisliuk_coeff[k];
    h_eflag(i) = r->energy_flag;
    for (int k = 0; k < 2; k++) h_energy(i,k) = r->energy_coeff[k];
    for (int k = 0; k < SRA_KK_MAXCOEFF; k++)
      h_coeff(i,k) = (k < r->ncoeff) ? r->coeff[k] : 0.0;
    h_nreactant(i) = r->nreactant;
    h_nproduct(i) = r->nproduct;
    h_nprod_g(i) = r->nprod_g;
    h_nprod_g_tot(i) = r->nprod_g_tot;
    h_cmodel_ip(i) = r->cmodel_ip;
    h_cmodel_jp(i) = r->cmodel_jp;
    for (int k = 0; k < r->nreactant && k < SRA_KK_MAXREACTANT; k++) {
      h_rstate(i,k) = r->state_reactants[k][0];
      h_rpart(i,k) = r->part_reactants[k];
      h_rstoich(i,k) = r->stoich_reactants[k];
      h_rad(i,k) = r->reactants_ad_index[k];
    }
    for (int k = 0; k < r->nproduct && k < SRA_KK_MAXPRODUCT; k++) {
      h_pstate(i,k) = r->state_products[k][0];
      h_ppart(i,k) = r->part_products[k];
      h_pstoich(i,k) = r->stoich_products[k];
      h_pad(i,k) = r->products_ad_index[k];
      h_products(i,k) = r->products[k];
    }
  }

  Kokkos::deep_copy(d_reactions_n,h_reactions_n);
  Kokkos::deep_copy(d_list,h_list);
  Kokkos::deep_copy(d_type,h_type);
  Kokkos::deep_copy(d_style,h_style);
  Kokkos::deep_copy(d_kreact,h_kreact);
  Kokkos::deep_copy(d_kisliuk_flag,h_kflag);
  Kokkos::deep_copy(d_kisliuk,h_kisliuk);
  Kokkos::deep_copy(d_energy_flag,h_eflag);
  Kokkos::deep_copy(d_energy,h_energy);
  Kokkos::deep_copy(d_coeff,h_coeff);
  Kokkos::deep_copy(d_nreactant,h_nreactant);
  Kokkos::deep_copy(d_nproduct,h_nproduct);
  Kokkos::deep_copy(d_nprod_g,h_nprod_g);
  Kokkos::deep_copy(d_nprod_g_tot,h_nprod_g_tot);
  Kokkos::deep_copy(d_cmodel_ip,h_cmodel_ip);
  Kokkos::deep_copy(d_cmodel_jp,h_cmodel_jp);
  Kokkos::deep_copy(d_rstate,h_rstate);
  Kokkos::deep_copy(d_rpart,h_rpart);
  Kokkos::deep_copy(d_rstoich,h_rstoich);
  Kokkos::deep_copy(d_rad,h_rad);
  Kokkos::deep_copy(d_pstate,h_pstate);
  Kokkos::deep_copy(d_ppart,h_ppart);
  Kokkos::deep_copy(d_pstoich,h_pstoich);
  Kokkos::deep_copy(d_pad,h_pad);
  Kokkos::deep_copy(d_products,h_products);

  // keep pending GS deltas/marks across runs, as the CPU does (it allocates
  //   and zeroes species_delta/mark once); only (re)zero them on a size change

  alloc_state_kokkos(0);
}

/* ----------------------------------------------------------------------
   (re)allocate per-state-slot device storage:
     FACE => 6 box faces, SURF => nlocal+nghost
   force = 1: always re-create + zero the deltas/mark (grid changed)
   force = 0: keep existing deltas/mark if their size is unchanged
------------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::alloc_state_kokkos(int force)
{
  nstate_ = (mode == SRA_KK::FACE) ? nface : (surf->nlocal + surf->nghost);
  int ns = MAX(nstate_,1);

  // device state views are (re)allocated here; force pre_react() to push the
  //   current host state to the device on its next call

  state_synced_to_device = 0;

  d_total_state = DAT::t_int_1d("sra:total_state",ns);
  d_area = DAT::t_float_1d("sra:area",ns);
  d_weight = DAT::t_float_1d("sra:weight",ns);
  d_species_state = DAT::t_int_2d("sra:species_state",ns,nspecies_surf);

  if (force || k_species_delta.extent(0) != (size_t) ns ||
      k_species_delta.extent(1) != (size_t) nspecies_surf) {
    k_species_delta = DAT::tdual_int_2d("sra:species_delta",ns,nspecies_surf);
    d_species_delta = k_species_delta.view_device();
    Kokkos::deep_copy(d_species_delta,0);
    d_species_delta_backup =
      DAT::t_int_2d("surf_react_adsorb:species_delta_backup",ns,nspecies_surf);
  }

  if (force || k_mark.extent(0) != (size_t) ns) {
    k_mark = DAT::tdual_int_1d("sra:mark",ns);
    d_mark = k_mark.view_device();
    Kokkos::deep_copy(d_mark,0);
    d_mark_backup = DAT::t_int_1d("surf_react_adsorb:mark_backup",ns);
  }
}

/* ----------------------------------------------------------------------
   sync per-face state host->device and refresh particle/scalar views
   called each step from the surf collide pre_collide
------------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::pre_react()
{
  ParticleKokkos* particle_kk = (ParticleKokkos*) particle;
  particle_kk->sync(Device,PARTICLE_MASK|SPECIES_MASK);
  d_particles = particle_kk->k_particles.view_device();
  d_species = particle_kk->k_species.view_device();

  fnum_ = update->fnum;

  // cmodel scatter state: boltz, collide rot/vib styles, per-cmodel RNG

  boltz_ = update->boltz;
  rotstyle_ = SRA_KK::NONE;
  if (Pointers::collide) rotstyle_ = Pointers::collide->rotstyle;
  vibstyle_ = SRA_KK::NONE;
  if (Pointers::collide) vibstyle_ = Pointers::collide->vibstyle;

  // fix vibmode levels for the cll scatter of several discrete modes

  vibmode_view();

#ifdef SPARTA_KOKKOS_EXACT
  for (int idx = 0; idx < SRA_KK_MAXMODELS; idx++)
    if (cmodel_pool[idx]) d_cmodel_rand[idx] = cmodel_pool[idx]->get_state();
#endif

  // SURF mode: refresh host state pointers to the current local custom arrays
  //   (they may have been reallocated/spread since last step)

  if (mode == SRA_KK::SURF) {
    total_state = surf->eivec_local[surf->ewhich[total_state_index]];
    species_state = surf->eiarray_local[surf->ewhich[species_state_index]];
    area = surf->edvec_local[surf->ewhich[area_index]];
    weight = surf->edvec_local[surf->ewhich[weight_index]];
  }

  // copy current per-slot state host->device
  // host state (total_state/species_state) only changes on sync steps (in
  //   tally_update), so skip the copy while the device copy is already current

  if (!state_synced_to_device) {
    auto h_total = Kokkos::create_mirror_view(d_total_state);
    auto h_area = Kokkos::create_mirror_view(d_area);
    auto h_weight = Kokkos::create_mirror_view(d_weight);
    auto h_sstate = Kokkos::create_mirror_view(d_species_state);
    for (int i = 0; i < nstate_; i++) {
      h_total(i) = total_state[i];
      h_area(i) = area[i];
      h_weight(i) = weight[i];
      for (int j = 0; j < nspecies_surf; j++)
        h_sstate(i,j) = species_state[i][j];
    }
    Kokkos::deep_copy(d_total_state,h_total);
    Kokkos::deep_copy(d_area,h_area);
    Kokkos::deep_copy(d_weight,h_weight);
    Kokkos::deep_copy(d_species_state,h_sstate);

    // pre_react() runs on the blitted image of this class; record the flag
    //   on the live object too, else the next blit resets it to 0

    state_synced_to_device = 1;
    ((SurfReactAdsorbKokkos *) surf->sr[this_index])->state_synced_to_device = 1;
  }
}

/* ----------------------------------------------------------------------
   device view of the fix vibmode levels, for the cll scatter of a
     species with several discrete vibrational modes
   vibmode_flag_ = 1 if the vibmode attribute exists
------------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::vibmode_view()
{
  int index_vibmode = particle->find_custom((char *) "vibmode");
  vibmode_flag_ = (index_vibmode >= 0);
  if (!vibmode_flag_) return;

  ParticleKokkos* particle_kk = (ParticleKokkos*) particle;
  particle_kk->sync(Device,CUSTOM_MASK);
  auto h_ewhich = particle_kk->k_ewhich.view_host();
  d_vibmode = particle_kk->k_eiarray.view_host()
    [h_ewhich[index_vibmode]].k_view.view_device();
}

/* ----------------------------------------------------------------------
   release the particle-list reference retained by pre_react()
   called from the surf collide post_collide(); the next copy() blits over
   this member without releasing, which would orphan the reference
------------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::post_react()
{
  d_particles = {};
  d_species = {};
  d_vibmode = {};
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::tally_reset()
{
  SurfReact::tally_reset();
  Kokkos::deep_copy(d_nsingle,0);
  Kokkos::deep_copy(d_tally_single,0);
}

/* ----------------------------------------------------------------------
   bring device tallies + per-face deltas to host, then run the host
   state-sync logic (MPI reduce + per-face state update), then re-zero
------------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::tally_update()
{
  // PS (on-surface) chemistry desorbs/inserts particles on the host inside the
  //   base tally_update(); make the host particle list current first so
  //   add_particle() appends to up-to-date data, and mark host-modified after
  //   so the device picks up the new particles on the next sync

  ParticleKokkos* particle_kk = (ParticleKokkos*) particle;

  // the base tally_update() accumulates GS reaction counts every step, but
  //   consumes the per-slot deltas/mark and runs PS chemistry (host particle
  //   insertion) only on a sync step; gate the expensive D2H/H2D transfers on
  //   the sync step so a ps/gsps run does not round-trip state every step

  const int sync_step = (update->ntimestep % nsync == 0);

  // PS chemistry desorbs/inserts particles on the host inside the base
  //   tally_update(); make the host particle list current first so
  //   add_particle() appends to up-to-date data

  if (psflag && sync_step) particle_kk->sync(Host,PARTICLE_MASK|CUSTOM_MASK);

  // device -> host: reaction counts (consumed by the base every step)

  Kokkos::deep_copy(h_nsingle,d_nsingle);
  Kokkos::deep_copy(h_tally_single,d_tally_single);
  nsingle = h_nsingle();
  for (int i = 0; i < nlist_gs; i++) tally_single[i] = h_tally_single[i];

  // device -> host: perspecies deltas (+ mark for SURF) accumulated since sync;
  //   only update_state_*() consumes them, and only on a sync step

  if (sync_step) {
    k_species_delta.modify_device();
    k_species_delta.sync_host();
    auto h_delta = k_species_delta.view_host();
    for (int i = 0; i < nstate_; i++)
      for (int j = 0; j < nspecies_surf; j++)
        species_delta[i][j] = h_delta(i,j);

    if (mode == SRA_KK::SURF) {
      k_mark.modify_device();
      k_mark.sync_host();
      auto h_m = k_mark.view_host();
      for (int i = 0; i < nstate_; i++) mark[i] = h_m(i);
    }
  }

  // host logic: accumulate tallies and (every nsync) sync per-slot state;
  //   update_state_face()/update_state_surf() re-zero host species_delta
  //   (and update_state_surf clears mark)

  // Particle::add_particle() in the PS chemistry can grow the particle
  //   arrays.  ParticleKokkos::grow() resizes on the device, which leaves the
  //   host a fresh uninitialized mirror unless auto_sync refreshes it, and
  //   add_particle() then appends to that; the modify(Host) below would push
  //   it over every device particle.  Run the host code under auto_sync, as
  //   ModifyKokkos does for a non-Kokkos fix, so grow() keeps the host current

  const int prev_auto_sync = sparta->kokkos->auto_sync;
  if (psflag && sync_step) sparta->kokkos->auto_sync = 1;
  SurfReactAdsorb::tally_update();
  sparta->kokkos->auto_sync = prev_auto_sync;

  // update_state_face()/update_state_surf() above rewrite the per-surf custom
  //   arrays (surf->edvec_local, surf_react_adsorb.cpp:612-613) on the host.
  //   Nothing here claimed them, so a later SurfKokkos::sync(Device,
  //   CUSTOM_MASK) finds clean counters, copies nothing, and the device keeps
  //   the previous step's surface state -- invisible where both sides share
  //   one allocation, wrong on a GPU.  The watch detector reports it as
  //   "surf:dvector ... this sync_device has nothing to copy".
  //   Go through the SurfKokkos wrapper, not the dual views directly, so the
  //   mask reaches the custom arrays.
  //   Only on a sync step: SurfReactAdsorb::tally_update() returns at its top
  //   on every other one (surf_react_adsorb.cpp:1194), so nothing has touched
  //   the custom arrays and claiming them would make the next
  //   sync(Device,CUSTOM_MASK) re-upload the owned *and* spread arrays for
  //   nothing.

  if (sync_step) ((SurfKokkos *) surf)->modify(Host,CUSTOM_MASK);

  // PS chemistry may have appended particles on the host

  //   and add_particle() zeroed their custom attributes there

  if (psflag && sync_step) particle_kk->modify(Host,PARTICLE_MASK|CUSTOM_MASK);

  // mirror re-zeroed host deltas (+ mark) back to device (only on a sync step)

  if (sync_step) {
    auto h_delta = k_species_delta.view_host();
    for (int i = 0; i < nstate_; i++)
      for (int j = 0; j < nspecies_surf; j++)
        h_delta(i,j) = species_delta[i][j];
    k_species_delta.modify_host();
    k_species_delta.sync_device();
    if (mode == SRA_KK::SURF) {
      auto h_m = k_mark.view_host();
      for (int i = 0; i < nstate_; i++) h_m(i) = mark[i];
      k_mark.modify_host();
      k_mark.sync_device();
    }
    Kokkos::deep_copy(d_nsingle,0);
    Kokkos::deep_copy(d_tally_single,0);

    // host per-slot state was just updated by update_state_*(); force
    //   pre_react() to re-push it to the device on the next step

    state_synced_to_device = 0;
  }
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::backup()
{
  ParticleKokkos* particle_kk = (ParticleKokkos*) particle;
  d_particles = particle_kk->k_particles.view_device();

  // a react/retry grow reallocates the custom arrays too

  vibmode_view();

  // snapshot the reaction tallies and the cross-step per-slot deltas so a
  //   react/retry re-run does not double-count them; d_species_delta and
  //   d_mark persist across steps until a sync step, so they cannot simply
  //   be zeroed on restore (unlike surf_react global/prob)

  // all backup storage is allocated on the live object (ctor,
  //   alloc_state_kokkos(), init_cmodels_kokkos()): backup() runs on a
  //   blitted image, where an allocation would be orphaned by the next blit

  Kokkos::deep_copy(d_nsingle_backup,d_nsingle);
  Kokkos::deep_copy(d_tally_single_backup,d_tally_single);
  Kokkos::deep_copy(d_species_delta_backup,d_species_delta);
  if (mode == SRA_KK::SURF)
    Kokkos::deep_copy(d_mark_backup,d_mark);

#ifdef SPARTA_KOKKOS_EXACT
  memcpy(random_backup,random,sizeof(RanKnuth));

  // the device scatter kernels draw from each cmodel's own RanKnuth (thread 0
  //   of its RandPoolWrap IS the host SurfCollide's generator), so those
  //   streams must be rewound on a retry too, else the re-run diverges

  for (int idx = 0; idx < SRA_KK_MAXMODELS; idx++) {
    if (!cmodel_pool[idx]) continue;
    RanKnuth *cmrand = cmodels[idx]->random;
    if (!cmrand) continue;
    if (!cmodel_random_backup[idx]) continue;
    memcpy(cmodel_random_backup[idx],cmrand,sizeof(RanKnuth));
  }
#endif
}

/* ---------------------------------------------------------------------- */

void SurfReactAdsorbKokkos::restore()
{
  Kokkos::deep_copy(d_nsingle,d_nsingle_backup);
  Kokkos::deep_copy(d_tally_single,d_tally_single_backup);
  Kokkos::deep_copy(d_species_delta,d_species_delta_backup);
  if (mode == SRA_KK::SURF)
    Kokkos::deep_copy(d_mark,d_mark_backup);

#ifdef SPARTA_KOKKOS_EXACT
  memcpy(random,random_backup,sizeof(RanKnuth));

  for (int idx = 0; idx < SRA_KK_MAXMODELS; idx++) {
    if (!cmodel_random_backup[idx]) continue;
    memcpy(cmodels[idx]->random,cmodel_random_backup[idx],
           sizeof(RanKnuth));
  }
#endif
}
