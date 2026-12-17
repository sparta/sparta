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
#include "surf_collide_specular.h"
#include "particle.h"
#include "surf.h"
#include "surf_react.h"
#include "modify.h"
#include "math_extra.h"
#include "error.h"

using namespace SPARTA_NS;

/* ---------------------------------------------------------------------- */

SurfCollideSpecular::SurfCollideSpecular(SPARTA *sparta, int narg, char **arg) :
  SurfCollide(sparta, narg, arg)
{
  if (narg < 2 || narg > 3) error->all(FLERR,"Illegal surf_collide specular command");

  // optional args

  noslip_flag = 0;

  int iarg = 2;
  while (iarg < narg) {
    if (strcmp(arg[iarg],"noslip") == 0) {
      noslip_flag = 1;
      iarg += 1;
    } else
      error->all(FLERR,"Illegal surf_collide specular command");
  }

  // plain specular is a reflection about the surface normal and nothing else,
  //   so a caller with an axis-aligned normal can do it by negating one
  //   velocity component.  noslip is not: it negates all three

  mirror_flag = !noslip_flag;
}

/* ----------------------------------------------------------------------
   particle collision with surface with optional chemistry
   ip = particle with current x = collision pt, current v = incident v
   isurf = index of surface element
   norm = surface normal unit vector
   isr = index of reaction model if >= 0, -1 for no chemistry
   ip = reset to NULL if destroyed by chemistry
   return jp = new particle if created by chemistry
   return reaction = index of reaction (1 to N) that took place, 0 = no reaction
   resets particle(s) to post-collision outward velocity
------------------------------------------------------------------------- */

Particle::OnePart *SurfCollideSpecular::
collide(Particle::OnePart *&ip, double &,
        int isurf, double *norm, int isr, int &reaction)
{
  nsingle++;

  // if surface chemistry defined, attempt reaction
  // reaction = 1 to N for which reaction took place, 0 for none
  // velreset = 1 if reaction reset post-collision velocity, else 0

  Particle::OnePart iorig;
  Particle::OnePart *jp = NULL;
  reaction = 0;
  int velreset = 0;

  // isp_in,epool = species and energy of the incoming particle

  int isp_in = -1;
  double epool = 0.0;

  if (isr >= 0) {
    if (modify->n_surf_react) memcpy(&iorig,ip,sizeof(Particle::OnePart));
    isp_in = ip->ispecies;
    epool = pool_energy(ip,ip - particle->particles,NULL);
    reaction = surf->sr[isr]->react(ip,isurf,norm,jp,velreset);
    if (reaction) surf->nreact_one++;
  }

  // specular or noslip reflection for each particle
  // only if SurfReact did not already reset velocities
  // also both particles need to trigger any fixes
  //   to update per-particle properties which depend on
  //   temperature of the particle, e.g. fix vibmode and fix ambipolar
  // NOTE: not doing this for this specular model,
  //   since temperature does not change, would need to add a twall arg

  if (ip) {
    if (!velreset) {
      if (noslip_flag) {

        // noslip reflection
        // reflect incident v, all three components

        MathExtra::negate3(ip->v);
      } else {

        // specular reflection

        MathExtra::reflect3(ip->v,norm);
      }
    }

    //if (modify->n_update_custom) {
    //  int i = ip - particle->particles;
    //  modify->update_custom(i,twall,twall,twall,vstream);
    //}
  }

  if (jp) {
    if (!velreset) {
      if (noslip_flag) {

        // noslip reflection
        // reflect incident v, all three components.

        MathExtra::negate3(jp->v);
      } else {

        // specular reflection

        MathExtra::reflect3(jp->v,norm);
      }
    }

    //if (modify->n_update_custom) {
    //  int j = jp - particle->particles;
    //  modify->update_custom(j,twall,twall,twall,vstream);
    //}
  }

  // a reaction that reset the velocities, e.g. surf_react adsorb with a
  //   collision model, gives the wall temperature for the custom
  //   attributes; this model has none

  if (velreset && modify->n_update_custom) {
    double vzero[3] = {0.0,0.0,0.0};
    if (ip) custom_update(ip,0,0.0,0.0,vzero,velreset,isr,reaction);
    if (jp) custom_update(jp,1,0.0,0.0,vzero,velreset,isr,reaction);
  }

  // call any fixes with a surf_react() method
  // they may reset j to -1, e.g. fix ambipolar
  //   in which case newly created j is deleted

  if (reaction && modify->n_surf_react) {
    int i = -1;
    if (ip) i = ip - particle->particles;
    int j = -1;
    if (jp) j = jp - particle->particles;
    modify->surf_react(&iorig,i,j);
    if (jp && j < 0) {
      jp = NULL;
      particle->nlocal--;
    }
  }

  // a reaction changed a species: share the incoming energy over the
  //   products and an ambipolar electron, along the reflected direction

  // only surf_react prob changes a species without resetting velocities
  //   and has an RNG; adsorb reactions exchange energy with surface species

  RanKnuth *rng = reaction ? surf->sr[isr]->rng() : NULL;

  if (reaction && !velreset && rng && pool_needed(ip,jp,isp_in)) {
    double dir[3];
    memcpy(dir,ip->v,3*sizeof(double));
    double len = MathExtra::len3(dir);
    if (len > 0.0) MathExtra::scale3(1.0/len,dir);
    pool_reshare(epool,ip,jp,norm,len > 0.0 ? dir : NULL,NULL,rng);
  }

  return jp;
}

/* ----------------------------------------------------------------------
   wrapper on specular() method to perform collision for a single particle
   pass in 1 flag (optional) to match command-line args for style specular
   flags, coeffs can be NULL
   called by SurfReactAdsorb
------------------------------------------------------------------------- */

void SurfCollideSpecular::wrapper(Particle::OnePart *p, double *norm,
                                  int *flags, double *coeffs)
{
  if (flags)
    noslip_flag = flags[0];

  if (noslip_flag) MathExtra::negate3(p->v);
  else MathExtra::reflect3(p->v,norm);
}

/* ----------------------------------------------------------------------
   return flags and coeffs for this SurfCollide instance to caller
------------------------------------------------------------------------- */

void SurfCollideSpecular::flags_and_coeffs(int *flags, double *coeffs)
{
  flags[0] = noslip_flag;
}
