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

#ifndef SPARTA_SURF_COLLIDE_POOL_KOKKOS_H
#define SPARTA_SURF_COLLIDE_POOL_KOKKOS_H

#include "math.h"
#include "sparta.h"
#include "update.h"
#include "collide.h"
#include "particle_kokkos.h"
#include "kokkos_type.h"
#include "sparta_masks.h"
#include "math_const.h"
#include "fix_ambipolar_kokkos.h"
#include "fix_vibmode_kokkos.h"

namespace SPARTA_NS {

/* ----------------------------------------------------------------------
   energy of a surface reaction's products on a wall that exchanges no
     energy with the gas: device version of SurfCollide::pool_energy(),
     pool_needed(), pool_reshare(), for the specular, adiabatic and
     piston Kokkos styles, see surf_collide.cpp
   draws random numbers in the same order as the host version
------------------------------------------------------------------------- */

class SurfCollidePoolKokkos {
 public:
  t_species_1d d_species;
  double boltz;
  int rotflag,vibstyle;
  int ambi_flag,vibmode_flag,especies;

  enum{NONE,DISCRETE,SMOOTH};

  /* ----------------------------------------------------------------------
     set up on the host before a move, ambi/vibmode = fix ambipolar/vibmode
       Kokkos fix or NULL
  ------------------------------------------------------------------------- */

  void setup(SPARTA *sparta, FixAmbipolarKokkos *afix, FixVibmodeKokkos *vfix)
  {
    ParticleKokkos *particle_kk = (ParticleKokkos *) sparta->particle;
    particle_kk->sync(Device,SPECIES_MASK);
    d_species = particle_kk->k_species.view_device();
    boltz = sparta->update->boltz;

    rotflag = 0;
    vibstyle = NONE;
    if (sparta->collide) {
      rotflag = (sparta->collide->rotstyle != NONE);
      vibstyle = sparta->collide->vibstyle;
    }

    ambi_flag = afix ? 1 : 0;
    especies = afix ? afix->especies : -1;
    vibmode_flag = vfix ? 1 : 0;
  }

  void cleanup() { d_species = {}; }

  /* ----------------------------------------------------------------------
     energy of particle P (index i) in the frame vframe (NULL = wall at
       rest), with its electron if it is an ambipolar ion
  ------------------------------------------------------------------------- */

  template<class FA>
  KOKKOS_INLINE_FUNCTION
  double energy(const Particle::OnePart *p, int i, const double *vframe,
                const FA &fa) const
  {
    double vrel[3];
    for (int k = 0; k < 3; k++) vrel[k] = p->v[k] - (vframe ? vframe[k] : 0.0);
    double e = 0.5 * d_species[p->ispecies].mass *
      (vrel[0]*vrel[0] + vrel[1]*vrel[1] + vrel[2]*vrel[2]) + p->erot + p->evib;

    if (ambi_flag && fa.ionambi(i)) {
      for (int k = 0; k < 3; k++)
        vrel[k] = fa.velambi(i,k) - (vframe ? vframe[k] : 0.0);
      e += 0.5 * d_species[especies].mass *
        (vrel[0]*vrel[0] + vrel[1]*vrel[1] + vrel[2]*vrel[2]);
    }
    return e;
  }

  /* ----------------------------------------------------------------------
     1 if the reaction of a particle of species isp_in changed a species
  ------------------------------------------------------------------------- */

  KOKKOS_INLINE_FUNCTION
  int needed(const Particle::OnePart *ip, const Particle::OnePart *jp,
             int isp_in) const
  {
    if (!ip) return 0;
    if (ip->ispecies != isp_in) return 1;
    if (jp && jp->ispecies != isp_in) return 1;
    return 0;
  }

  /* ----------------------------------------------------------------------
     share energy E over products IP (index i) and JP (index j, NULL = none)
  ------------------------------------------------------------------------- */

  template<class RG, class FA, class FV>
  KOKKOS_INLINE_FUNCTION
  void reshare(double e, Particle::OnePart *ip, int i,
               Particle::OnePart *jp, int j, const double *norm,
               const double *dir, const double *vframe, RG &rg,
               const FA &fa, const FV &fv) const
  {
    const double AdjustFactor = 0.99999999;
    enum{TRANS,ROT,VIB,ELEC};

    Particle::OnePart *plist[2] = {ip,jp};
    int index[2] = {i,j};
    int np = jp ? 2 : 1;

    int eflag[2] = {0,0};
    if (ambi_flag)
      for (int k = 0; k < np; k++) eflag[k] = fa.ionambi(index[k]);

    int ckind[8],cpart[8];
    double cshape[8];
    int nc = 0;
    double stotal = 0.0;

    for (int k = 0; k < np; k++) {
      int isp = plist[k]->ispecies;
      if (rotflag && d_species[isp].rotdof > 0) {
        ckind[nc] = ROT; cpart[nc] = k; cshape[nc] = 0.5*d_species[isp].rotdof;
        stotal += cshape[nc++];
      }
      if (vibstyle == SMOOTH && d_species[isp].vibdof >= 2) {
        ckind[nc] = VIB; cpart[nc] = k; cshape[nc] = 0.5*d_species[isp].vibdof;
        stotal += cshape[nc++];
      }
      if (eflag[k]) {
        ckind[nc] = ELEC; cpart[nc] = k; cshape[nc] = 2.0;
        stotal += cshape[nc++];
      }
      ckind[nc] = TRANS; cpart[nc] = k; cshape[nc] = 2.0;
      stotal += cshape[nc++];
    }

    for (int k = 0; k < np; k++) {
      Particle::OnePart *p = plist[k];
      int isp = p->ispecies;
      p->erot = 0.0;
      p->evib = 0.0;
      if (vibstyle != DISCRETE || d_species[isp].vibdof < 2) continue;

      int nmode = d_species[isp].vibdof == 2 ? 1 : d_species[isp].nvibmode;
      for (int imode = 0; imode < nmode; imode++) {
        double quantum = boltz * d_species[isp].vibtemp[imode];
        int maxlevel = static_cast<int> (e / quantum);
        if (maxlevel == 0) {
          if (vibmode_flag) fv.level(index[k],imode) = 0;
          continue;
        }
        int level;
        double elevel;
        do {
          level = static_cast<int> (rg.drand() * (maxlevel+AdjustFactor));
          elevel = level * quantum;
        } while (elevel > e || pow(1.0 - elevel/e,stotal-1.0) < rg.drand());
        if (vibmode_flag) fv.level(index[k],imode) = level;
        p->evib += elevel;
        e -= elevel;
      }
    }

    double ec[8];
    for (int m = 0; m < nc; m++) {
      if (m == nc-1) ec[m] = e;
      else {
        ec[m] = e * beta(rg,cshape[m],stotal-cshape[m]);
        e -= ec[m];
        stotal -= cshape[m];
      }
    }

    for (int m = 0; m < nc; m++) {
      Particle::OnePart *p = plist[cpart[m]];
      if (ckind[m] == ROT) p->erot = ec[m];
      else if (ckind[m] == VIB) p->evib = ec[m];
      else if (ckind[m] == TRANS) {
        double speed = sqrt(2.0*ec[m] / d_species[p->ispecies].mass);
        if (dir) for (int k = 0; k < 3; k++) p->v[k] = speed*dir[k];
        else cosine(p->v,speed,norm,rg);
        if (vframe) for (int k = 0; k < 3; k++) p->v[k] += vframe[k];
      } else {
        double ve[3];
        double speed = sqrt(2.0*ec[m] / d_species[especies].mass);
        cosine(ve,speed,norm,rg);
        for (int k = 0; k < 3; k++)
          fa.velambi(index[cpart[m]],k) = ve[k] + (vframe ? vframe[k] : 0.0);
      }
    }
  }

  /* ----------------------------------------------------------------------
     v = velocity of magnitude speed, cosine-law direction about norm
  ------------------------------------------------------------------------- */

  template<class RG>
  KOKKOS_INLINE_FUNCTION
  void cosine(double *v, double speed, const double *norm, RG &rg) const
  {
    double t1[3],t2[3],a[3] = {0.0,0.0,0.0};
    int imin = 0;
    if (fabs(norm[1]) < fabs(norm[imin])) imin = 1;
    if (fabs(norm[2]) < fabs(norm[imin])) imin = 2;
    a[imin] = 1.0;
    t1[0] = norm[1]*a[2] - norm[2]*a[1];
    t1[1] = norm[2]*a[0] - norm[0]*a[2];
    t1[2] = norm[0]*a[1] - norm[1]*a[0];
    double len = sqrt(t1[0]*t1[0] + t1[1]*t1[1] + t1[2]*t1[2]);
    for (int k = 0; k < 3; k++) t1[k] /= len;
    t2[0] = norm[1]*t1[2] - norm[2]*t1[1];
    t2[1] = norm[2]*t1[0] - norm[0]*t1[2];
    t2[2] = norm[0]*t1[1] - norm[1]*t1[0];

    double f = rg.drand();
    double theta = MathConst::MY_2PI * rg.drand();
    double vperp = speed * sqrt(1.0 - f);
    double vtan = speed * sqrt(f);
    for (int k = 0; k < 3; k++)
      v[k] = vperp*norm[k] + vtan*(cos(theta)*t1[k] + sin(theta)*t2[k]);
  }

  /* ----------------------------------------------------------------------
     sample x from the Beta(a,b) distribution, a,b >= 1
  ------------------------------------------------------------------------- */

  template<class RG>
  KOKKOS_INLINE_FUNCTION
  double beta(RG &rg, double a, double b) const
  {
    if (a == 1.0 && b == 1.0) return rg.drand();
    if (a == 1.0) return 1.0 - pow(rg.drand(),1.0/b);
    if (b == 1.0) return pow(rg.drand(),1.0/a);

    double xm = (a-1.0) / (a+b-2.0);
    double x,y;
    do {
      x = rg.drand();
      y = pow(x/xm,a-1.0) * pow((1.0-x)/(1.0-xm),b-1.0);
    } while (y < rg.drand());
    return x;
  }
};

}

#endif
