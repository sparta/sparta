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

#ifdef SURF_COLLIDE_CLASS

SurfCollideStyle(piston/kk,SurfCollidePistonKokkos)

#else

#ifndef SPARTA_SURF_COLLIDE_PISTON_KOKKOS_H
#define SPARTA_SURF_COLLIDE_PISTON_KOKKOS_H

#include "surf_collide_piston.h"
#include "kokkos_type.h"
#include "error.h"
#include "Kokkos_Random.hpp"
#include "rand_pool_wrap.h"
#include "surf_collide_pool_kokkos.h"
#include "kokkos_copy.h"
#include "fix_ambipolar_kokkos.h"
#include "fix_vibmode_kokkos.h"
#include "surf_react_global_kokkos.h"
#include "surf_react_prob_kokkos.h"
#include "surf_react_adsorb_kokkos.h"

namespace SPARTA_NS {

class SurfCollidePistonKokkos : public SurfCollidePiston {
 public:

  enum{PKEEP,PINSERT,PDONE,PDISCARD,PENTRY,PEXIT,PSURF};   // several files

  SurfCollidePistonKokkos(class SPARTA *, int, char **);
  SurfCollidePistonKokkos(class SPARTA *);
  void init();
  void pre_collide();
  void post_collide();
  void backup();
  void restore();

 private:

  // bigint scalars: mirror SurfCollide::nsingle and Surf::nreact_one,
  //   which can exceed 2^31 in one step at large per-proc particle counts

  typedef Kokkos::DualView<bigint[2], DeviceType::array_layout, DeviceType> tdual_bigint_2;
  typedef tdual_bigint_2::t_dev t_bigint_2;
  typedef tdual_bigint_2::t_host t_host_bigint_2;
  t_bigint_2 d_scalars;
  t_host_bigint_2 h_scalars;

  DAT::t_bigint_scalar d_nsingle;
  DAT::t_bigint_scalar d_nreact_one;

  HAT::t_bigint_scalar h_nsingle;
  HAT::t_bigint_scalar h_nreact_one;

  t_particle_1d d_particles;

  int ambi_flag,vibmode_flag;
  FixAmbipolarKokkos* afix_kk;
  FixVibmodeKokkos* vfix_kk;
  KKCopy<FixAmbipolarKokkos> fix_ambi_kk_copy;
  KKCopy<FixVibmodeKokkos> fix_vibmode_kk_copy;
  SurfCollidePoolKokkos pool;

  // the active surf react models this model may dispatch to, partitioned by
  //   style.  Two representations, selected by SPARTA_KOKKOS_FIXED_LISTS (see
  //   kokkos_type.h); the device dispatch site in collide_kokkos() below is
  //   written once, against the KK_SR_* accessors defined there.

#ifdef SPARTA_KOKKOS_FIXED_LISTS
  int sr_type_list[KOKKOS_MAX_TOT_SURF_REACT];
  int sr_map[KOKKOS_MAX_TOT_SURF_REACT];
  KKCopy<SurfReactGlobalKokkos> sr_kk_global_copy[KOKKOS_MAX_SURF_REACT_PER_TYPE];
  KKCopy<SurfReactProbKokkos> sr_kk_prob_copy[KOKKOS_MAX_SURF_REACT_PER_TYPE];
  KKCopy<SurfReactAdsorbKokkos> sr_kk_adsorb_copy[KOKKOS_MAX_SURF_REACT_PER_TYPE];
#else
  DAT::tdual_int_1d k_sr_type_list,k_sr_map;
  DAT::t_int_1d d_sr_type_list,d_sr_map;
  DAT::tdual_char_1d k_sr_global,k_sr_prob,k_sr_adsorb;
  DAT::t_char_1d d_sr_global,d_sr_prob,d_sr_adsorb;
#endif

 public:

  /* ----------------------------------------------------------------------
     particle collision with surface with optional chemistry
     ip = particle with current x = collision pt, current v = incident v
     isurf = index of surface element
     norm = surface normal unit vector
     isr = index of reaction model if >= 0, -1 for no chemistry
     ip = set to NULL if destroyed by chemistry
     return jp = new particle if created by chemistry
     return reaction = index of reaction (1 to N) that took place, 0 = no reaction
     resets particle(s) to post-collision outward velocity
  ------------------------------------------------------------------------- */

  template<int REACT, int ATOMIC_REDUCTION>
  KOKKOS_INLINE_FUNCTION
  Particle::OnePart* collide_kokkos(Particle::OnePart *&ip, double &dtremain,
                                    int isurf, const double *norm, int isr, int &reaction,
                                    const DAT::t_int_scalar &d_retry, const DAT::t_int_scalar &d_nlocal) const
  {
    if (ATOMIC_REDUCTION == 0)
      d_nsingle()++;
    else
      Kokkos::atomic_inc(&d_nsingle());

    // norm will be in single coordinate direction
    // dim = 0,1,2 for wall (or surface) with norm parallel to x,y,z
    // which = 0/1 for wall (or surface) with +/- normal (lo/hi wall)
    // wall = velocity of the wall, moving away from the incident particle

    int dim,which;

    if (norm[0] != 0.0) {
      dim = 0;
      if (norm[0] < 0.0) which = 1;
      else which = 0;
    } else if (norm[1] != 0.0) {
      dim = 1;
      if (norm[1] < 0.0) which = 1;
      else which = 0;
    } else {
      dim = 2;
      if (norm[2] < 0.0) which = 1;
      else which = 0;
    }

    double wall[3] = {0.0,0.0,0.0};
    wall[dim] = which ? vwall : -vwall;

    // if surface chemistry defined, attempt reaction
    // reaction = 1 to N for which reaction took place, 0 for none
    // velreset = 1 if reaction reset post-collision velocity, else 0
    // isp_in,epool = species and energy in the wall frame of the
    //   incoming particle

    Particle::OnePart iorig;
    Particle::OnePart *jp = NULL;
    reaction = 0;
    int velreset = 0;
    int sr_type = -1;
    int m = -1;
    int isp_in = -1;
    double epool = 0.0;

    // isr < 0 means this surface element or box face has no reaction model,
    //   even though this surf collide instance is used somewhere that does.
    //   REACT is a compile-time flag for the whole kernel, so the runtime test
    //   is still needed; the host makes the same one
    //   (surf_collide_diffuse.cpp:146 "if (isr >= 0)").  Without it,
    //   KK_SR_TYPE(-1) reads out of bounds and dispatches on garbage

    if (REACT && isr >= 0) {
      if (ambi_flag || vibmode_flag) memcpy(&iorig,ip,sizeof(Particle::OnePart));

      sr_type = KK_SR_TYPE(isr);
      m = KK_SR_MAP(isr);
      isp_in = ip->ispecies;
      epool = pool.energy(ip,ip - d_particles.data(),wall,fix_ambi_kk_copy.obj);

      if (sr_type == 0) {
        reaction = KK_SR_GLOBAL(m).
          react_kokkos<ATOMIC_REDUCTION>(ip,isurf,norm,jp,velreset,d_retry,d_nlocal);
      } else if (sr_type == 1) {
        reaction = KK_SR_PROB(m).
          react_kokkos<ATOMIC_REDUCTION>(ip,isurf,norm,jp,velreset,d_retry,d_nlocal);
      } else if (sr_type == 2) {
        reaction = KK_SR_ADSORB(m).
          react_kokkos<ATOMIC_REDUCTION>(ip,isurf,norm,jp,velreset,d_retry,d_nlocal);
      }

      if (reaction) {
        if (ATOMIC_REDUCTION == 0)
          d_nreact_one()++;
        else
          Kokkos::atomic_inc(&d_nreact_one());
      }
    }

    // a reaction that reset the velocities (surf_react adsorb with a
    //   collision model) gives the wall temperature for the custom
    //   attributes; this model has none

    if (REACT && velreset && sr_type == 2 && (ambi_flag || vibmode_flag)) {
      const double vzero[3] = {0.0,0.0,0.0};
      for (int k = 0; k < 2; k++) {
        Particle::OnePart *p = k ? jp : ip;
        if (!p) continue;
        int index = p - d_particles.data();
        double temp,tvib;
        KK_SR_ADSORB(m).product_temp_kokkos(reaction,k,p->ispecies,temp,tvib);
        if (ambi_flag)
          fix_ambi_kk_copy.obj.update_custom_kokkos(index,temp,temp,tvib,vzero);
        if (vibmode_flag)
          fix_vibmode_kk_copy.obj.update_custom_kokkos(index,temp,temp,tvib,vzero);
      }
    }

    // call any fixes with a surf_react() method
    // they may reset j to -1, e.g. fix ambipolar
    //   in which case newly created j is deleted

    if (REACT && reaction && ambi_flag) {
      int i = -1;
      if (ip) i = ip - d_particles.data();
      int j = -1;
      if (jp) j = jp - d_particles.data();
      int j_orig = j;
      fix_ambi_kk_copy.obj.surf_react_kokkos(&iorig,i,j);
      if (jp && j < 0) {
        d_particles[j_orig].flag = PDISCARD;
        jp = NULL;
      }
    }

    // ip = NULL if destroyed by chemistry: no reflection, as in the
    //   diffuse model
    // also skip reflection if reaction already reset post-collision velocity
    // jp = particle created by chemistry, a copy of ip at the collision
    //   point with ip's incident velocity

    if (ip && !velreset) {

      // xwall = initial position of wall (collision pt)
      // xorig = initial coordinate component
      // vorig = initial velocity component

      double xwall = ip->x[dim];
      double vorig = ip->v[dim];
      double xorig = xwall - vorig*(dt - dtremain);

      // piston reflection: see eqs 12.30 and 12.31 in Bird 1994, p 288
      // reflect the velocity in the wall frame: uprime = 2*wall - vorig
      // a reaction that changed a species instead shares the incoming
      //   energy over the products and an ambipolar electron, in the wall
      //   frame along the reflected direction
      // only surf_react prob changes species without resetting velocities

      if (REACT && reaction && sr_type == 1 && pool.needed(ip,jp,isp_in)) {
        double dir[3];
        for (int k = 0; k < 3; k++) dir[k] = ip->v[k] - wall[k];
        dir[dim] = -dir[dim];
        double len = sqrt(dir[0]*dir[0] + dir[1]*dir[1] + dir[2]*dir[2]);
        if (len > 0.0) for (int k = 0; k < 3; k++) dir[k] /= len;
        auto rand_gen = KK_SR_PROB(m).rng_get();
        pool.reshare(epool,ip,ip - d_particles.data(),
                     jp,jp ? jp - d_particles.data() : -1,norm,
                     len > 0.0 ? dir : NULL,wall,rand_gen,
                     fix_ambi_kk_copy.obj,fix_vibmode_kk_copy.obj);
        KK_SR_PROB(m).rng_free(rand_gen);
      } else {
        ip->v[dim] = 2.0*wall[dim] - vorig;
        if (jp) jp->v[dim] = ip->v[dim];
      }

      // xprime = post-collision coordinate component of each particle
      // a particle is deleted if xprime is not inside the box
      // a product with its own reflected velocity has its own remaining
      //   time, UpdateKokkos::move() keeps a nonzero one, also if ip is
      //   deleted

      double dtremain_i = 0.0, dtremain_j = 0.0;
      int iin = piston_final(ip->v[dim],vorig,wall[dim],xwall,xorig,which,
                             dtremain_i);
      int jin = 0;
      if (jp) jin = piston_final(jp->v[dim],vorig,wall[dim],xwall,xorig,
                                which,dtremain_j);

      if (jp && !jin) {
        jp->flag = PDISCARD;
        jp = NULL;
      }

      if (iin) dtremain = dtremain_i;
      else ip = NULL;
      if (jp) jp->dtremain = dtremain_j;
    }

    return jp;
  };

  /* ----------------------------------------------------------------------
     final coordinate of a particle reflected with velocity component uprime
       from the wall at xwall moving with w, having started the step at
       xorig with vorig; it hits the moving wall after tc and then moves
       with uprime, which reduces to eq 12.31 of Bird 1994 for
       uprime = 2w - vorig
     return 1 and the remaining time dtr if the particle is inside the box,
       0 if not
  ------------------------------------------------------------------------- */

  KOKKOS_INLINE_FUNCTION
  int piston_final(double uprime, double vorig, double w, double xwall,
                   double xorig, int which, double &dtr) const
  {
    double xprime = 2.0*xwall - xorig + uprime*dt;
    double du = uprime - (2.0*w - vorig);
    if (du != 0.0) {
      double tc = dt;
      if (vorig != w) tc = MIN(MAX((xwall - xorig)/(vorig - w),0.0),dt);
      xprime -= tc*du;
    }
    if (which == 0 && xprime <= xwall) return 0;
    if (which == 1 && xprime >= xwall) return 0;
    dtr = (xprime - xwall) / uprime;
    return 1;
  }
};

}

#endif
#endif

/* ERROR/WARNING messages:

E: Illegal ... command

Self-explanatory.  Check the input script syntax and compare to the
documentation for the command.  You can use -echo screen as a
command-line option when running SPARTA to see the offending line.

*/
