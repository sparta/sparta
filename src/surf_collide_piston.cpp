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
#include "surf_collide_piston.h"
#include "particle.h"
#include "surf.h"
#include "surf_react.h"
#include "update.h"
#include "domain.h"
#include "modify.h"
#include "input.h"
#include "math_extra.h"
#include "error.h"

using namespace SPARTA_NS;

/* ---------------------------------------------------------------------- */

SurfCollidePiston::SurfCollidePiston(SPARTA *sparta, int narg, char **arg) :
  SurfCollide(sparta, narg, arg)
{
  if (narg != 3) error->all(FLERR,"Illegal surf_collide piston command");

  vwall = input->numeric(FLERR,arg[2]);
  if (vwall <= 0.0) error->all(FLERR,"Surf_collide piston velocity <= 0.0");
}

/* ---------------------------------------------------------------------- */

void SurfCollidePiston::init()
{
  SurfCollide::init();

  dt = update->dt;

  // check that this model only assigned to surfs with axis-aligned normals
  // index = position in surf->sc list that this SurfCollide instance is

  int index;
  for (index = 0; index < surf->nsc; index++)
    if (this == surf->sc[index]) break;

  int flag = 0;

  if (domain->dimension == 2) {
    Surf::Line *lines = surf->lines;
    int nsurf = surf->nlocal + surf->nghost;
    for (int i = 0; i < nsurf; i++)
      if (lines[i].isc == index) {
        if (lines[i].norm[0] != 0.0 && lines[i].norm[1] != 0.0) flag++;
      }
  }

  if (domain->dimension == 3) {
    Surf::Tri *tris = surf->tris;
    int nsurf = surf->nlocal + surf->nghost;
    for (int i = 0; i < nsurf; i++)
      if (tris[i].isc == index) {
        if (tris[i].norm[0] != 0.0 && tris[i].norm[1] != 0.0) flag++;
        if (tris[i].norm[1] != 0.0 && tris[i].norm[2] != 0.0) flag++;
        if (tris[i].norm[2] != 0.0 && tris[i].norm[0] != 0.0) flag++;
      }
  }

  // lines/tris only store local+ghost surfs, so sum flag across procs

  int flagall;
  MPI_Allreduce(&flag,&flagall,1,MPI_INT,MPI_SUM,world);

  if (flagall) error->all(FLERR,"Surf_collide piston assigned to "
                       "surface with non axis-aligned normal");
}

/* ----------------------------------------------------------------------
   particle collision with surface with optional chemistry
   ip = particle with current x = collision pt, current v = incident v
   dtremain = portion of timestep remaining
   isurf = index of surface element
   norm = surface normal unit vector
   isr = index of reaction model if >= 0, -1 for no chemistry
   ip = reset to NULL if destroyed by chemistry
   return jp = new particle if created by chemistry
   return reaction = index of reaction (1 to N) that took place, 0 = no reaction
   resets particle(s) to post-collision outward velocity
   update dtremain
------------------------------------------------------------------------- */

Particle::OnePart *SurfCollidePiston::
collide(Particle::OnePart *&ip, double &dtremain,
        int isurf, double *norm, int isr, int &reaction)
{
  nsingle++;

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
  int isp_in = -1;
  double epool = 0.0;

  if (isr >= 0) {
    if (modify->n_surf_react) memcpy(&iorig,ip,sizeof(Particle::OnePart));
    isp_in = ip->ispecies;
    epool = pool_energy(ip,ip - particle->particles,wall);
    reaction = surf->sr[isr]->react(ip,isurf,norm,jp,velreset);
    if (reaction) surf->nreact_one++;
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

    // only surf_react prob changes a species without resetting velocities
    //   and has an RNG; adsorb reactions exchange energy with surface species

    RanKnuth *rng = reaction ? surf->sr[isr]->rng() : NULL;

    if (reaction && rng && pool_needed(ip,jp,isp_in)) {
      double dir[3];
      for (int k = 0; k < 3; k++) dir[k] = ip->v[k] - wall[k];
      dir[dim] = -dir[dim];
      double len = MathExtra::len3(dir);
      if (len > 0.0) MathExtra::scale3(1.0/len,dir);
      pool_reshare(epool,ip,jp,norm,len > 0.0 ? dir : NULL,wall,rng);
    } else {
      ip->v[dim] = 2.0*wall[dim] - vorig;
      if (jp) jp->v[dim] = ip->v[dim];
    }

    // xprime = post-collision coordinate component of each particle
    // a particle is deleted if xprime is not inside the box
    // formula for dtremain works for both which = 0/1
    //   since numerator and denominator are always same sign

    double dtremain_i,dtremain_j;
    int iin = piston_final(ip->v[dim],vorig,wall[dim],xwall,xorig,which,
                           dtremain_i);
    int jin = 0;
    if (jp) jin = piston_final(jp->v[dim],vorig,wall[dim],xwall,xorig,which,
                              dtremain_j);

    if (jp && !jin) {
      jp = NULL;
      particle->nlocal--;
    }

    // a product with its own reflected velocity has its own remaining
    //   time, Update::move() keeps a nonzero one, also if ip is deleted

    if (iin) dtremain = dtremain_i;
    else ip = NULL;
    if (jp) jp->dtremain = dtremain_j;
  }

  return jp;
}

/* ----------------------------------------------------------------------
   final coordinate of a particle reflected with velocity component uprime
     from the wall at xwall moving with w, having started the step at xorig
     with vorig; it hits the moving wall after tc and then moves with
     uprime, which reduces to eq 12.31 of Bird 1994 for uprime = 2w - vorig
   return 1 and the remaining time dtr if the particle is inside the box,
     0 if not
------------------------------------------------------------------------- */

int SurfCollidePiston::piston_final(double uprime, double vorig, double w,
                                    double xwall, double xorig, int which,
                                    double &dtr)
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
