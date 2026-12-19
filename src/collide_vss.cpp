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
#include "stdlib.h"
#include "collide_vss.h"
#include "grid.h"
#include "update.h"
#include "particle.h"
#include "mixture.h"
#include "collide.h"
#include "react.h"
#include "comm.h"
#include "compute.h"
#include "fix_vibmode.h"
#include "random_knuth.h"
#include "math_const.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;
using namespace MathConst;

enum{NONE,DISCRETE,SMOOTH};            // several files
enum{CONSTANT,VARIABLE};

#define MAXLINE 1024
#define EPSZERO 1.0e-14

/* ---------------------------------------------------------------------- */

CollideVSS::CollideVSS(SPARTA *sparta, int narg, char **arg) :
  Collide(sparta, narg, arg)
{
  if (narg < 3) error->all(FLERR,"Illegal collide command");

  // optional args

  relaxflag = CONSTANT;

  int iarg = 3;
  while (iarg < narg) {
    if (strcmp(arg[iarg],"relax") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal collide command");
      if (strcmp(arg[iarg+1],"constant") == 0) relaxflag = CONSTANT;
      else if (strcmp(arg[iarg+1],"variable") == 0) relaxflag = VARIABLE;
      else error->all(FLERR,"Illegal collide command");
      iarg += 2;
    } else error->all(FLERR,"Illegal collide command");
  }

  // proc 0 reads file to extract params for current species
  // broadcasts params to all procs

  nparams = particle->nspecies;
  if (nparams == 0)
    error->all(FLERR,"Cannot use collide command with no species defined");

  memory->create(params,nparams,nparams,"collide:params");
  if (comm->me == 0) read_param_file(arg[2]);
  MPI_Bcast(params[0],nparams*nparams*sizeof(Params),MPI_BYTE,0,world);

  // allocate per-species prefactor array

  memory->create(prefactor,nparams,nparams,"collide:prefactor");
}

/* ---------------------------------------------------------------------- */

CollideVSS::~CollideVSS()
{
  if (copymode) return;

  memory->destroy(params);
  memory->destroy(prefactor);
}

/* ---------------------------------------------------------------------- */

void CollideVSS::init()
{
  // initially read-in per-species params must match current species list

  if (nparams != particle->nspecies)
    error->all(FLERR,"VSS parameters do not match current species");

  Collide::init();
}

/* ----------------------------------------------------------------------
   estimate a good value for vremax for a group pair in any grid cell
   called by Collide parent in init()
------------------------------------------------------------------------- */

double CollideVSS::vremax_init(int igroup, int jgroup)
{
  // parent has set mixture ptr
  // vscale and mix2group are indexed by mixture species im,
  //   params and prefactor by particle species isp = mixture->species[im]

  double *vscale = mixture->vscale;
  int *mix2group = mixture->mix2group;
  int *mspecies = mixture->species;
  int nspecies = mixture->nspecies;

  double vrmgroup = 0.0;

  for (int im = 0; im < nspecies; im++) {
    if (mix2group[im] != igroup) continue;
    int isp = mspecies[im];
    for (int jm = 0; jm < nspecies; jm++) {
      if (mix2group[jm] != jgroup) continue;
      int jsp = mspecies[jm];

      double cxs = params[isp][jsp].diam*params[isp][jsp].diam*MY_PI;
      prefactor[isp][jsp] = cxs * pow(2.0*update->boltz*params[isp][jsp].tref/
        params[isp][jsp].mr,params[isp][jsp].omega-0.5) /
        tgamma(2.5-params[isp][jsp].omega);
      double beta = MAX(vscale[im],vscale[jm]);
      double vrm = 2.0 * cxs * beta;
      vrmgroup = MAX(vrmgroup,vrm);
    }
  }

  return vrmgroup;
}

/* ---------------------------------------------------------------------- */

double CollideVSS::attempt_collision(int icell, int np, double volume)
{
  double fnum = update->fnum;
  double dt = update->dt;

  double nattempt;

  // MCF scheme: attempt count is a Poisson variate whose mean is the
  //   majorant collision frequency x timestep, remain is not used

  if (mcflag)
    return random->poisson(0.5 * np * (np-1) *
                           vremax[icell][0][0] * dt * fnum / volume);

  if (remainflag) {
    nattempt = 0.5 * np * (np-1) *
      vremax[icell][0][0] * dt * fnum / volume + remain[icell][0][0];
    remain[icell][0][0] = nattempt - static_cast<int> (nattempt);
  } else {
    nattempt = 0.5 * np * (np-1) *
      vremax[icell][0][0] * dt * fnum / volume + random->uniform();
  }

  return nattempt;
}

/* ---------------------------------------------------------------------- */

double CollideVSS::attempt_collision(int icell, int igroup, int jgroup,
                                     double volume)
{
 double fnum = update->fnum;
 double dt = update->dt;

 double nattempt;

 // return 2x the value for igroup != jgroup, since no J,I pairing

 // compute npairs in double, else the igroup != jgroup int*int product
 //   can overflow a 32-bit int for large per-cell group counts

 double npairs;
 if (igroup == jgroup) npairs = 0.5 * ngroup[igroup] * (ngroup[igroup]-1);
 else npairs = (double) ngroup[igroup] * (ngroup[jgroup]);
 //else npairs = 0.5 * ngroup[igroup] * (ngroup[jgroup]);

 nattempt = npairs * vremax[icell][igroup][jgroup] * dt * fnum / volume;

 // MCF scheme: attempt count is a Poisson variate whose mean is the
 //   majorant collision frequency x timestep, remain is not used

 if (mcflag) return random->poisson(nattempt);

 if (remainflag) {
   nattempt += remain[icell][igroup][jgroup];
   remain[icell][igroup][jgroup] = nattempt - static_cast<int> (nattempt);
 } else nattempt += random->uniform();

 return nattempt;
}

/* ----------------------------------------------------------------------
   determine if collision actually occurs
   1 = yes, 0 = no
   update vremax either way
------------------------------------------------------------------------- */

int CollideVSS::test_collision(int icell, int igroup, int jgroup,
                               Particle::OnePart *ip, Particle::OnePart *jp)
{
  double *vi = ip->v;
  double *vj = jp->v;
  int ispecies = ip->ispecies;
  int jspecies = jp->ispecies;
  double du  = vi[0] - vj[0];
  double dv  = vi[1] - vj[1];
  double dw  = vi[2] - vj[2];
  double vr2 = du*du + dv*dv + dw*dw;

  // prevent division by zero

  if (vr2 < EPSZERO && params[ispecies][jspecies].omega >= 1.0)
    return 0;

  double vro = pow(vr2,1.0-params[ispecies][jspecies].omega);

  // although the vremax is calculated for the group,
  // the individual collisions calculated species dependent vre

  double vre = vro*prefactor[ispecies][jspecies];
  vremax[icell][igroup][jgroup] = MAX(vre,vremax[icell][igroup][jgroup]);
  if (vremax[icell][igroup][jgroup] == 0.0) return 0;
  if (vre/vremax[icell][igroup][jgroup] < random->uniform()) return 0;
  precoln.vr2 = vr2;
  return 1;
}

/* ---------------------------------------------------------------------- */

void CollideVSS::setup_collision(Particle::OnePart *ip, Particle::OnePart *jp)
{
  Particle::Species *species = particle->species;

  int isp = ip->ispecies;
  int jsp = jp->ispecies;

  precoln.vr = sqrt(precoln.vr2);

  precoln.ave_rotdof = 0.5 * (species[isp].rotdof + species[jsp].rotdof);
  precoln.ave_vibdof = 0.5 * (species[isp].vibdof + species[jsp].vibdof);
  precoln.ave_dof = (precoln.ave_rotdof  + precoln.ave_vibdof)/2.;

  double imass = precoln.imass = species[isp].mass;
  double jmass = precoln.jmass = species[jsp].mass;

  precoln.etrans = 0.5 * params[isp][jsp].mr * precoln.vr2;
  precoln.erot = ip->erot + jp->erot;
  precoln.evib = ip->evib + jp->evib;

  precoln.eint   = precoln.erot + precoln.evib;
  precoln.etotal = precoln.etrans + precoln.eint;

  // COM velocity calculated using reactant masses

  double divisor = 1.0 / (imass+jmass);
  double *vi = ip->v;
  double *vj = jp->v;
  precoln.ucmf = ((imass*vi[0])+(jmass*vj[0])) * divisor;
  precoln.vcmf = ((imass*vi[1])+(jmass*vj[1])) * divisor;
  precoln.wcmf = ((imass*vi[2])+(jmass*vj[2])) * divisor;

  postcoln.etrans = precoln.etrans;
  postcoln.erot = 0.0;
  postcoln.evib = 0.0;
  postcoln.eint = 0.0;
  postcoln.etotal = precoln.etotal;
}

/* ---------------------------------------------------------------------- */

int CollideVSS::perform_collision(Particle::OnePart *&ip,
                                  Particle::OnePart *&jp,
                                  Particle::OnePart *&kp)
{
  int m,reaction,kspecies;
  double x[3],v[3];
  Particle::OnePart *p3;

  // no 3rd particle unless a reaction creates one
  // caller passes kp to gas_tally() even if no reaction occurs

  kp = NULL;

  // if gas-phase chemistry defined, attempt and perform reaction
  // if a 3rd particle is created, its kspecies >= 0 is returned
  // if 2nd particle is removed, its jspecies is set to -1
  // reaction = 0 if no reaction occurs
  // reaction = 1 to N for which reaction occurs
  // reaction is returned to caller

  if (react)
    reaction = react->attempt(ip,jp,precoln.etrans,precoln.erot,
                              precoln.evib,postcoln.etotal,kspecies);
  else reaction = 0;

  // just collision, no reaction

  if (!reaction) {
    if (precoln.ave_dof > 0.0) EEXCHANGE_NonReactingEDisposal(ip,jp);
    SCATTER_TwoBodyScattering(ip,jp);
    return reaction;
  }

  // reaction took place
  // repartition energy and perform velocity scattering for I,J,K particles
  // reaction may have changed species of I,J particles
  // J,K particles may have been removed or created by reaction

  kp = NULL;

  // add 3rd K particle if reaction created it
  // index of new K particle = nlocal-1
  // if add_particle() performs a realloc:
  //   make copy of x,v, then repoint ip,jp to new particles data struct
  //   unless electron

  if (kspecies >= 0) {
    int id = MAXSMALLINT*random->uniform();

    Particle::OnePart *particles = particle->particles;
    memcpy(x,ip->x,3*sizeof(double));
    memcpy(v,ip->v,3*sizeof(double));
    int ielectron_flag = (ambiflag && ip->ispecies == ambispecies);
    int jelectron_flag = (ambiflag && jp->ispecies == ambispecies);
    int reallocflag =
      particle->add_particle(id,kspecies,ip->icell,x,v,0.0,0.0);
    if (reallocflag) {
      if (!ielectron_flag)
        ip = particle->particles + (ip - particles);
      if (!jelectron_flag)
        jp = particle->particles + (jp - particles);
    }

    kp = &particle->particles[particle->nlocal-1];
    EEXCHANGE_ReactingEDisposal(ip,jp,kp);
    SCATTER_ThreeBodyScattering(ip,jp,kp);

  // remove 2nd J particle if recombination reaction removed it
  // p3 is 3rd particle participating in energy exchange

  } else if (jp->ispecies < 0) {
    double *vi = ip->v;
    double *vj = jp->v;

    double divisor = 1.0 / (precoln.imass + precoln.jmass);
    double ucmf = ((precoln.imass*vi[0]) + (precoln.jmass*vj[0])) * divisor;
    double vcmf = ((precoln.imass*vi[1]) + (precoln.jmass*vj[1])) * divisor;
    double wcmf = ((precoln.imass*vi[2]) + (precoln.jmass*vj[2])) * divisor;

    vi[0] = ucmf;
    vi[1] = vcmf;
    vi[2] = wcmf;

    jp = NULL;
    p3 = react->recomb_part3;

    // properly account for 3rd body energy with another call to setup_collision()
    // it needs relative velocity of recombined species and 3rd body

    double *vp3 = p3->v;
    double du  = vi[0] - vp3[0];
    double dv  = vi[1] - vp3[1];
    double dw  = vi[2] - vp3[2];
    double vr2 = du*du + dv*dv + dw*dw;
    precoln.vr2 = vr2;

    // internal energy of ip particle is already included
    //   in postcoln.etotal returned from react->attempt()
    // but still need to add 3rd body internal energy

    double partial_energy =  postcoln.etotal + p3->erot + p3->evib;

    ip->erot = 0;
    ip->evib = 0;
    p3->erot = 0;
    p3->evib = 0;

    // returned postcoln.etotal will increment only the
    //   relative translational energy between recombined species and 3rd body
    // add back partial_energy to get full total energy

    setup_collision(ip,p3);
    postcoln.etotal += partial_energy;

    // if no internal DOF, all of the total energy goes to translation

    if (precoln.ave_dof > 0.0) EEXCHANGE_ReactingEDisposal(ip,p3,jp);
    else postcoln.etrans = postcoln.etotal;
    SCATTER_TwoBodyScattering(ip,p3);

  } else {
    EEXCHANGE_ReactingEDisposal(ip,jp,kp);
    SCATTER_TwoBodyScattering(ip,jp);
  }

  return reaction;
}

/* ---------------------------------------------------------------------- */

void CollideVSS::SCATTER_TwoBodyScattering(Particle::OnePart *ip,
                                           Particle::OnePart *jp)
{
  double ua,vb,wc;
  double vrc[3];

  Particle::Species *species = particle->species;
  double *vi = ip->v;
  double *vj = jp->v;
  int isp = ip->ispecies;
  int jsp = jp->ispecies;
  double mass_i = species[isp].mass;
  double mass_j = species[jsp].mass;

  double alpha_r = 1.0 / params[isp][jsp].alpha;

  double eps = random->uniform() * 2*MY_PI;
  if (fabs(alpha_r - 1.0) < 0.001) {
    double vr = sqrt(2.0 * postcoln.etrans / params[isp][jsp].mr);
    double cosX = 2.0*random->uniform() - 1.0;
    double sinX = sqrt(1.0 - cosX*cosX);
    ua = vr*cosX;
    vb = vr*sinX*cos(eps);
    wc = vr*sinX*sin(eps);
  } else {
    double scale = sqrt((2.0 * postcoln.etrans) / (params[isp][jsp].mr * precoln.vr2));
    double cosX = 2.0*pow(random->uniform(),alpha_r) - 1.0;
    double sinX = sqrt(1.0 - cosX*cosX);
    vrc[0] = vi[0]-vj[0];
    vrc[1] = vi[1]-vj[1];
    vrc[2] = vi[2]-vj[2];
    double d = sqrt(vrc[1]*vrc[1]+vrc[2]*vrc[2]);
    if (d > 1.0e-6) {
      ua = scale * ( cosX*vrc[0] + sinX*d*sin(eps) );
      vb = scale * ( cosX*vrc[1] + sinX*(precoln.vr*vrc[2]*cos(eps) -
                                         vrc[0]*vrc[1]*sin(eps))/d );
      wc = scale * ( cosX*vrc[2] - sinX*(precoln.vr*vrc[1]*cos(eps) +
                                         vrc[0]*vrc[2]*sin(eps))/d );
    } else {
      ua = scale * ( cosX*vrc[0] );
      vb = scale * ( sinX*vrc[0]*cos(eps) );
      wc = scale * ( sinX*vrc[0]*sin(eps) );
    }
  }

  // new velocities for the products

  double divisor = 1.0 / (mass_i + mass_j);
  vi[0] = precoln.ucmf + (mass_j*divisor)*ua;
  vi[1] = precoln.vcmf + (mass_j*divisor)*vb;
  vi[2] = precoln.wcmf + (mass_j*divisor)*wc;
  vj[0] = precoln.ucmf - (mass_i*divisor)*ua;
  vj[1] = precoln.vcmf - (mass_i*divisor)*vb;
  vj[2] = precoln.wcmf - (mass_i*divisor)*wc;
}

/* ---------------------------------------------------------------------- */

void CollideVSS::EEXCHANGE_NonReactingEDisposal(Particle::OnePart *ip,
                                                Particle::OnePart *jp)
{

  double State_prob,Fraction_Rot,Fraction_Vib,E_Dispose;
  int i,rotdof,vibdof,max_level,ivib;

  Particle::OnePart *p;
  Particle::Species *species = particle->species;

  double AdjustFactor = 0.99999999;
  postcoln.erot = 0.0;
  postcoln.evib = 0.0;
  double pevib = 0.0;

  // handle each kind of energy disposal for non-reacting reactants

  if (precoln.ave_dof == 0) {
    ip->erot = 0.0;
    jp->erot = 0.0;
    ip->evib = 0.0;
    jp->evib = 0.0;

  } else {
    E_Dispose = precoln.etrans;

    // This is pairwise Borgnakke-Larsen relaxation: each internal mode that
    // relaxes adds back only its OWN energy (E_Dispose += p->erot; sample;
    // E_Dispose -= p->erot), so it exchanges energy with the translational
    // pool alone.  No shared multi-mode pool is formed, each exchange
    // independently satisfies detailed balance, and the exponent is the plain
    // translational one.  Do NOT add the reacting path's remaining_dof
    // (Dirichlet stick-breaking) correction here -- that correction exists
    // only because EEXCHANGE_ReactingEDisposal splits the full collision
    // energy among all modes at once from a single depleting pool.

    for (i = 0; i < 2; i++) {
      if (i == 0) p = ip;
      else p = jp;

      int sp = p->ispecies;
      rotdof = species[sp].rotdof;
      double rotn_phi = species[sp].rotrel;

      if (rotdof) {
        if (relaxflag == VARIABLE) rotn_phi = rotrel(sp,(i == 0 ? jp : ip)->ispecies,
                                                   E_Dispose+p->erot);
        if (rotn_phi >= random->uniform()) {
          if (rotstyle == NONE) {
            // return any rotational energy (e.g. from a restart file)
            //   to the translational pool, so energy is conserved
            E_Dispose += p->erot;
            p->erot = 0.0;
          } else if (rotstyle != NONE && rotdof == 2) {
            E_Dispose += p->erot;
            Fraction_Rot =
              1- pow(random->uniform(),
                     (1/(2.5-params[ip->ispecies][jp->ispecies].omega)));
            p->erot = Fraction_Rot * E_Dispose;
            E_Dispose -= p->erot;
          } else {
            E_Dispose += p->erot;
            p->erot = E_Dispose *
              sample_bl(random,0.5*species[sp].rotdof-1.0,
                        1.5-params[ip->ispecies][jp->ispecies].omega);
            E_Dispose -= p->erot;
          }
        }
      }
      postcoln.erot += p->erot;

      vibdof = species[sp].vibdof;
      double vibn_phi = species[sp].vibrel[0];

      if (vibdof) {
        if (relaxflag == VARIABLE) vibn_phi = vibrel(sp,(i == 0 ? jp : ip)->ispecies,
                                                   E_Dispose+p->evib);
        if (vibn_phi >= random->uniform()) {
          if (vibstyle == NONE) {
            // return any vibrational energy (e.g. from a restart file)
            //   to the translational pool, so energy is conserved
            E_Dispose += p->evib;
            p->evib = 0.0;

          } else if (vibdof == 2) {
            if (vibstyle == SMOOTH) {
              E_Dispose += p->evib;
              Fraction_Vib =
                1.0 - pow(random->uniform(),
                          (1.0/(2.5-params[ip->ispecies][jp->ispecies].omega)));
              p->evib= Fraction_Vib * E_Dispose;
              E_Dispose -= p->evib;

            } else if (vibstyle == DISCRETE) {
              E_Dispose += p->evib;
              max_level = static_cast<int>
                (E_Dispose / (update->boltz * species[sp].vibtemp[0]));
              do {
                ivib = static_cast<int>
                  (random->uniform()*(max_level+AdjustFactor));
                p->evib = ivib * update->boltz * species[sp].vibtemp[0];
                State_prob = pow((1.0 - p->evib / E_Dispose),
                                 (1.5 - params[ip->ispecies][jp->ispecies].omega));
              } while (State_prob < random->uniform());
              E_Dispose -= p->evib;

              // keep fix vibmode level consistent with evib

              if (index_vibmode >= 0)
                particle->eiarray[particle->ewhich[index_vibmode]]
                  [p - particle->particles][0] = ivib;
            }

          } else if (vibdof > 2) {
            if (vibstyle == SMOOTH) {
              E_Dispose += p->evib;
              p->evib = E_Dispose *
                sample_bl(random,0.5*species[sp].vibdof-1.0,
                          1.5-params[ip->ispecies][jp->ispecies].omega);
              E_Dispose -= p->evib;

            } else if (vibstyle == DISCRETE) {
              p->evib = 0.0;

              int nmode = particle->species[sp].nvibmode;
              int **vibmode =
                particle->eiarray[particle->ewhich[index_vibmode]];
              int pindex = p - particle->particles;

              for (int imode = 0; imode < nmode; imode++) {
                ivib = vibmode[pindex][imode];
                E_Dispose += ivib * update->boltz *
                  particle->species[sp].vibtemp[imode];
                max_level = static_cast<int>
                  (E_Dispose / (update->boltz * species[sp].vibtemp[imode]));

                do {
                  ivib = static_cast<int>
                    (random->uniform()*(max_level+AdjustFactor));
                  pevib = ivib * update->boltz * species[sp].vibtemp[imode];
                  State_prob = pow((1.0 - pevib / E_Dispose),
                                   (1.5 - params[ip->ispecies][jp->ispecies].omega));
                } while (State_prob < random->uniform());

                vibmode[pindex][imode] = ivib;
                p->evib += pevib;
                E_Dispose -= pevib;
              }
            }
          }
        }
        postcoln.evib += p->evib;
      } // end of vibdof if
    }
  }

  // compute portion of energy left over for scattering

  postcoln.eint = postcoln.erot + postcoln.evib;
  postcoln.etrans = E_Dispose;
}

/* ---------------------------------------------------------------------- */

void CollideVSS::SCATTER_ThreeBodyScattering(Particle::OnePart *ip,
                                               Particle::OnePart *jp,
                                               Particle::OnePart *kp)
{
  double vrc[3],ua,vb,wc;

  Particle::Species *species = particle->species;
  int isp = ip->ispecies;
  int jsp = jp->ispecies;
  int ksp = kp->ispecies;
  double mass_i = species[isp].mass;
  double mass_j = species[jsp].mass;
  double mass_k = species[ksp].mass;
  double mass_ij = mass_i + mass_j;
  double *vi = ip->v;
  double *vj = jp->v;
  double *vk = kp->v;

  double alpha_r = 1.0 / params[isp][jsp].alpha;
  double mr = mass_ij * mass_k / (mass_ij + mass_k);
  postcoln.eint = ip->erot + jp->erot + ip->evib + jp->evib
                + kp->erot + kp->evib;

  double cosX = 2.0*pow(random->uniform(), alpha_r) - 1.0;
  double sinX = sqrt(1.0 - cosX*cosX);
  double eps = random->uniform() * 2*MY_PI;

  if (fabs(alpha_r - 1.0) < 0.001) {
    double vr = sqrt(2*postcoln.etrans/mr);
    ua = vr*cosX;
    vb = vr*sinX*cos(eps);
    wc = vr*sinX*sin(eps);
  } else {
    double scale = sqrt((2.0*postcoln.etrans) / (mr*precoln.vr2));
    vrc[0] = vi[0]-vj[0];
    vrc[1] = vi[1]-vj[1];
    vrc[2] = vi[2]-vj[2];
    double d = sqrt(vrc[1]*vrc[1]+vrc[2]*vrc[2]);
    if (d > 1.E-6 ) {
      ua = scale * (cosX*vrc[0] + sinX*d*sin(eps));
      vb = scale * (cosX*vrc[1] + sinX*(precoln.vr*vrc[2]*cos(eps) -
                                        vrc[0]*vrc[1]*sin(eps))/d);
      wc = scale * (cosX*vrc[2] - sinX*(precoln.vr*vrc[1]*cos(eps) +
                                        vrc[0]*vrc[2]*sin(eps))/d);
    } else {
      ua = scale * cosX*vrc[0];
      vb = scale * sinX*vrc[0]*cos(eps);
      wc = scale * sinX*vrc[0]*sin(eps);
    }
  }

  // new velocities for the products

  double divisor = 1.0 / (mass_ij + mass_k);
  vi[0] = precoln.ucmf + (mass_k*divisor)*ua;
  vi[1] = precoln.vcmf + (mass_k*divisor)*vb;
  vi[2] = precoln.wcmf + (mass_k*divisor)*wc;
  vk[0] = precoln.ucmf - (mass_ij*divisor)*ua;
  vk[1] = precoln.vcmf - (mass_ij*divisor)*vb;
  vk[2] = precoln.wcmf - (mass_ij*divisor)*wc;
  vj[0] = vi[0];
  vj[1] = vi[1];
  vj[2] = vi[2];
}

/* ---------------------------------------------------------------------- */

void CollideVSS::EEXCHANGE_ReactingEDisposal(Particle::OnePart *ip,
                                             Particle::OnePart *jp,
                                             Particle::OnePart *kp)
{
  double State_prob,Fraction_Rot,Fraction_Vib;
  int i,numspecies,rotdof,vibdof,max_level,ivib;
  double aveomega,pevib;

  Particle::OnePart *p;
  Particle::Species *species = particle->species;
  double AdjustFactor = 0.99999999;

  if (!kp) {
    ip->erot = 0.0;
    jp->erot = 0.0;
    ip->evib = 0.0;
    jp->evib = 0.0;
    numspecies = 2;
    aveomega = params[ip->ispecies][jp->ispecies].omega;
  } else {
    ip->erot = 0.0;
    jp->erot = 0.0;
    kp->erot = 0.0;
    ip->evib = 0.0;
    jp->evib = 0.0;
    kp->evib = 0.0;
    numspecies = 3;
    aveomega = (params[ip->ispecies][ip->ispecies].omega + params[jp->ispecies][jp->ispecies].omega +
                params[kp->ispecies][kp->ispecies].omega)/3;
  }

  // Phase 1: total effective internal DOF competing for the shared energy pool,
  // used to correct the Larsen-Borgnakke exponent for sequential sampling
  // (Dirichlet stick-breaking).  A discrete vibrational mode holds less energy
  // than a classical 2-DOF oscillator, so it is counted by its instantaneous
  // effective DOF zeta_m = eff_vib_dof(theta_m,Tcoll), evaluated at the
  // collision temperature Tcoll of the whole pool, found self-consistently from
  //   E = (2.5-aveomega + sum_classical_dof/2)*kB*Tcoll
  //       + sum_m kB*theta_m/(exp(theta_m/Tcoll) - 1).
  // Counting discrete modes as a static 2 DOF instead overstates the competing
  // pool and starves rotation of energy.

  double E_Dispose = postcoln.etotal;
  double boltz = update->boltz;
  Particle::OnePart *plist[3] = {ip,jp,kp};

  double shape_classical = 2.5 - aveomega;   // translational shape (2.5-omega)
  double remaining_dof = 0.0;                // effective internal DOF left to draw
  int ndiscrete = 0;

  for (i = 0; i < numspecies; i++) {
    int sp = plist[i]->ispecies;
    if ((species[sp].rotdof > 0) && (rotstyle != NONE)) {
      shape_classical += 0.5 * species[sp].rotdof;
      remaining_dof += species[sp].rotdof;
    }
    if ((species[sp].vibdof > 0) && (vibstyle != NONE)) {
      if (vibstyle == DISCRETE) ndiscrete += species[sp].nvibmode;
      else {
        shape_classical += 0.5 * species[sp].vibdof;
        remaining_dof += species[sp].vibdof;
      }
    }
  }

  // collision temperature of the pool (classical unless discrete modes present)

  double tcoll = (shape_classical > 0.0) ? E_Dispose/(boltz*shape_classical) : 0.0;

  if (ndiscrete && E_Dispose > 0.0) {

    // flatten the discrete-mode frequencies once, skipping any theta <= 0
    // (a zero-frequency mode carries no energy and would make x/(exp(x)-1) NaN)

    double theta[3*Particle::MAXVIBMODE];
    int nflat = 0;
    for (i = 0; i < numspecies; i++) {
      int sp = plist[i]->ispecies;
      if ((species[sp].vibdof > 0) && (vibstyle == DISCRETE))
        for (int m = 0; m < species[sp].nvibmode; m++)
          if (species[sp].vibtemp[m] > 0.0) theta[nflat++] = species[sp].vibtemp[m];
    }

    // solve for the pool collision temperature, then add each discrete mode's
    // effective DOF at that temperature to the competing pool

    tcoll = vib_pool_temp(shape_classical,nflat,theta,E_Dispose);
    for (int m = 0; m < nflat; m++)
      remaining_dof += eff_vib_dof(theta[m],tcoll);
  }

  // Phase 2: Handle energy disposal for products with remaining_dof correction
  // to account for sequential sampling from shared pool (Dirichlet stick-breaking)

  for (i = 0; i < numspecies; i++) {
    if (i == 0) p = ip;
    else if (i == 1) p = jp;
    else p = kp;

    int sp = p->ispecies;
    rotdof = species[sp].rotdof;

    if (rotdof) {
      if (rotstyle == NONE) {
        p->erot = 0.0;
      } else if (rotdof == 2) {
        double b_rot = (1.5 - aveomega) + 0.5 * (remaining_dof - rotdof);
        Fraction_Rot =
          1.0 - pow(random->uniform(),(1.0/(1.0 + b_rot)));
        p->erot = Fraction_Rot * E_Dispose;
        E_Dispose -= p->erot;
        remaining_dof -= rotdof;

      } else if (rotdof > 2) {
        double b_rot = (1.5 - aveomega) + 0.5 * (remaining_dof - rotdof);
        p->erot = E_Dispose *
          sample_bl(random,0.5*species[sp].rotdof-1.0, b_rot);
        E_Dispose -= p->erot;
        remaining_dof -= rotdof;
      }
    }

    vibdof = species[sp].vibdof;

    if (vibdof) {
      if (vibstyle == NONE) {
        p->evib = 0.0;
      } else if (vibdof == 2 && vibstyle == DISCRETE) {
        double zeta = eff_vib_dof(species[sp].vibtemp[0],tcoll);
        double b_vib = (1.5 - aveomega) + 0.5 * (remaining_dof - zeta);
        max_level = static_cast<int>
          (E_Dispose / (boltz * species[sp].vibtemp[0]));
        do {
          ivib = static_cast<int>
            (random->uniform()*(max_level+AdjustFactor));
          p->evib = (double)
            (ivib * boltz * species[sp].vibtemp[0]);
          State_prob = pow((1.0 - p->evib / E_Dispose), b_vib);
        } while (State_prob < random->uniform());
        E_Dispose -= p->evib;
        remaining_dof -= zeta;

        // keep fix vibmode level consistent with evib

        if (index_vibmode >= 0) vibmode_levels(p)[0] = ivib;

      } else if (vibdof == 2 && vibstyle == SMOOTH) {
        double b_vib = (1.5 - aveomega) + 0.5 * (remaining_dof - vibdof);
        Fraction_Vib =
          1.0 - pow(random->uniform(),(1.0 / (1.0 + b_vib)));
        p->evib = Fraction_Vib * E_Dispose;
        E_Dispose -= p->evib;
        remaining_dof -= vibdof;

      } else if (vibdof > 2 && vibstyle == SMOOTH) {
          double b_vib = (1.5 - aveomega) + 0.5 * (remaining_dof - vibdof);
          p->evib = E_Dispose *
            sample_bl(random,0.5*species[sp].vibdof-1.0, b_vib);
          E_Dispose -= p->evib;
          remaining_dof -= vibdof;

      } else if (vibdof > 2 && vibstyle == DISCRETE) {
          p->evib = 0.0;

          int nmode = particle->species[sp].nvibmode;
          int *vibmode = vibmode_levels(p);

          for (int imode = 0; imode < nmode; imode++) {
            double zeta = eff_vib_dof(species[sp].vibtemp[imode],tcoll);
            max_level = static_cast<int>
            (E_Dispose / (boltz * species[sp].vibtemp[imode]));
            double b_vib = (1.5 - aveomega) + 0.5 * (remaining_dof - zeta);
            do {
              ivib = static_cast<int>
              (random->uniform()*(max_level+AdjustFactor));
              pevib = ivib * boltz * species[sp].vibtemp[imode];
              State_prob = pow((1.0 - pevib / E_Dispose), b_vib);
            } while (State_prob < random->uniform());

            vibmode[imode] = ivib;
            p->evib += pevib;
            E_Dispose -= pevib;
            remaining_dof -= zeta;
          }
        }
      }
    }

  // compute post-collision internal energies

  postcoln.erot = ip->erot + jp->erot;
  postcoln.evib = ip->evib + jp->evib;

  if (kp) {
    postcoln.erot += kp->erot;
    postcoln.evib += kp->evib;
  }

  // compute portion of energy left over for scattering

  postcoln.eint = postcoln.erot + postcoln.evib;
  postcoln.etrans = E_Dispose;
}

/* ---------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   instantaneous effective vibrational DOF of a single discrete SHO mode
   of characteristic temperature theta at collision temperature tcoll:
     zeta = 2x/(exp(x)-1), x = theta/tcoll
   returns 0 for a non-positive theta or tcoll (no energy, avoids 0/0)
------------------------------------------------------------------------- */

double CollideVSS::eff_vib_dof(double theta, double tcoll)
{
  if (theta <= 0.0 || tcoll <= 0.0) return 0.0;
  double x = theta / tcoll;
  return 2.0 * x / (exp(x) - 1.0);
}

/* ----------------------------------------------------------------------
   collision temperature Tcoll of an energy pool E shared by shape_classical
   translational+classical-internal shape (= 2.5-omega + sum classical dof/2)
   and nmode discrete SHO modes of characteristic temperatures theta[]:
     E = kB*( shape_classical*Tcoll + sum_m theta_m/(exp(theta_m/Tcoll)-1) )
   f(T) is monotone increasing with f(0+) = -E < 0, and the classical estimate
   Thi = E/(kB*shape_classical) ignores the vibrational heat capacity so
   f(Thi) >= 0; hence [0,Thi] brackets the root.  Solved with a safeguarded
   Newton iteration (bisection fallback) that converges quadratically in the
   typical case and cannot overshoot to a nonphysical temperature.
   Requires shape_classical > 0 and E > 0 (guaranteed by the caller).
------------------------------------------------------------------------- */

double CollideVSS::vib_pool_temp(double shape_classical, int nmode,
                                 double *theta, double E)
{
  double boltz = update->boltz;
  double Thi = E / (boltz * shape_classical);
  double Tlo = 0.0;
  double T = Thi;

  for (int iter = 0; iter < 30; iter++) {
    double f = boltz * shape_classical * T - E;
    double df = boltz * shape_classical;
    for (int m = 0; m < nmode; m++) {
      double x = theta[m] / T;
      if (x > 200.0) continue;             // frozen mode: exp overflow, ~0 term
      double ex = exp(x);
      double den = ex - 1.0;
      f  += boltz * theta[m] / den;
      df += boltz * theta[m]*theta[m] * ex / (T*T * den*den);
    }
    if (f > 0.0) Thi = T; else Tlo = T;    // keep [Tlo,Thi] bracketing the root
    double Tnew = T - f/df;                // Newton step
    if (!(Tnew > Tlo && Tnew < Thi))       // ... but stay inside the bracket
      Tnew = 0.5 * (Tlo + Thi);
    double delta = fabs(Tnew - T);
    T = Tnew;
    if (delta < 1.0e-4 * T) break;
  }
  return T;
}

/* ---------------------------------------------------------------------- */

double CollideVSS::sample_bl(RanKnuth *random, double Exp_1, double Exp_2)
{
  double Exp_s = Exp_1 + Exp_2;
  double x,y;
  do {
    x = random->uniform();
    y = pow(x*Exp_s/Exp_1, Exp_1)*pow((1.0-x)*Exp_s/Exp_2, Exp_2);
  } while (y < random->uniform());
  return x;
}

/* ----------------------------------------------------------------------
   compute a variable rotational relaxation parameter
------------------------------------------------------------------------- */

double CollideVSS::rotrel(int isp, int jsp, double Ec)
{
  // Because we are only relaxing one of the particles in each call, we only
  //  include its DoF, consistent with Bird 2013 (3.32)
  // relaxing species isp, partner jsp: a parameter given on an isp-jsp
  //   interspecies line (>= 0, Zrotinf and C1 > 0) overrides the one of isp

  const Params &own = params[isp][isp];
  const Params &pair = params[isp][jsp];
  double rotc1 = pair.rotc1 > 0.0 ? pair.rotc1 : own.rotc1;
  double rotc2 = pair.rotc2 >= 0.0 ? pair.rotc2 : own.rotc2;
  double rotc3 = pair.rotc3 >= 0.0 ? pair.rotc3 : own.rotc3;

  double Tr = Ec /(update->boltz *
                   (2.5-own.omega + particle->species[isp].rotdof/2.0));
  double rotphi = (1.0+rotc2/sqrt(Tr) + rotc3/Tr) / rotc1;
  return rotphi;
}

/* ----------------------------------------------------------------------
   compute a variable vibrational relaxation parameter
------------------------------------------------------------------------- */

double CollideVSS::vibrel(int isp, int jsp, double Ec)
{
  // relaxing species isp, partner jsp: a parameter given on an isp-jsp
  //   interspecies line (>= 0, Zrotinf and C1 > 0) overrides the one of isp

  const Params &own = params[isp][isp];
  const Params &pair = params[isp][jsp];
  double vibc1 = pair.vibc1 > 0.0 ? pair.vibc1 : own.vibc1;
  double vibc2 = pair.vibc2 >= 0.0 ? pair.vibc2 : own.vibc2;

  double Tr = Ec /(update->boltz * (3.5-own.omega));
  double vibphi = 1.0 / (vibc1/pow(Tr,own.omega) * exp(vibc2/pow(Tr,1.0/3.0)));
  return vibphi;
}

/* ----------------------------------------------------------------------
   read list of species defined in species file
   store info in filespecies and nfilespecies
   only invoked by proc 0
------------------------------------------------------------------------- */

void CollideVSS::read_param_file(char *fname)
{
  FILE *fp = fopen(fname,"r");
  if (fp == NULL) {
    char str[128];
    snprintf(str,sizeof(str),"Cannot open VSS parameter file %s",fname);
    error->one(FLERR,str);
  }

  // set all species diameters to -1, so can detect if not read
  // set all cross-species parameters to -1 to catch no-reads, as
  // well as user-selected average

  for (int i = 0; i < nparams; i++) {
    params[i][i].diam = -1.0;
    for ( int j = i+1; j<nparams; j++) {
      params[i][j].diam = params[i][j].omega = params[i][j].tref = -1.0;
      params[i][j].alpha = params[i][j].rotc1 = params[i][j].rotc2 = -1.0;
      params[i][j].rotc3 = params[i][j].vibc1 = params[i][j].vibc2 = -1.0;
    }
  }

  // read file line by line
  // skip blank lines or comment lines starting with '#'
  // all other lines must have at least REQWORDS, which depends on VARIABLE flag

  int REQWORDS = 5;
  if (relaxflag == VARIABLE) REQWORDS = 9;
  char **words = new char*[REQWORDS+1]; // one extra word in cross-species lines
  char line[MAXLINE];
  int isp,jsp;

  while (fgets(line,MAXLINE,fp)) {
    int pre = strspn(line," \t\n\r");
    if (pre == strlen(line) || line[pre] == '#') continue;

    int nwords = wordparse(REQWORDS+1,line,words);
    if (nwords < REQWORDS)
      error->one(FLERR,"Incorrect line format in VSS parameter file");

    isp = particle->find_species(words[0]);
    if (isp < 0) continue;

    jsp = particle->find_species(words[1]);

    // if we don't match a species with second word, but it's not a number,
    // skip the line (it involves a species we aren't using)
    if ( jsp < 0 &&  !(atof(words[1]) > 0) ) continue;

    if (jsp < 0 ) {
      params[isp][isp].diam = atof(words[1]);
      params[isp][isp].omega = atof(words[2]);
      params[isp][isp].tref = atof(words[3]);
      params[isp][isp].alpha = atof(words[4]);
      if (relaxflag == VARIABLE) {
        params[isp][isp].rotc1 = atof(words[5]);
        params[isp][isp].rotc2 = atof(words[6]);
        params[isp][isp].rotc3 = (MY_PI+MY_PI2*MY_PI2)*params[isp][isp].rotc2;
        params[isp][isp].rotc2 = (MY_PI*MY_PIS/2.)*sqrt(params[isp][isp].rotc2);
        params[isp][isp].vibc1 = atof(words[7]);
        params[isp][isp].vibc2 = atof(words[8]);
      }
    }else {
      if (nwords < REQWORDS+1)  // one extra word in cross-species lines
        error->one(FLERR,"Incorrect line format in VSS parameter file");
      params[isp][jsp].diam = params[jsp][isp].diam = atof(words[2]);
      params[isp][jsp].omega = params[jsp][isp].omega = atof(words[3]);
      params[isp][jsp].tref = params[jsp][isp].tref = atof(words[4]);
      params[isp][jsp].alpha = params[jsp][isp].alpha = atof(words[5]);
      if (relaxflag == VARIABLE) {
        params[isp][jsp].rotc1 = params[jsp][isp].rotc1 = atof(words[6]);
        params[isp][jsp].rotc2 = params[jsp][isp].rotc2 = atof(words[7]);
        params[isp][jsp].rotc3 = params[jsp][isp].rotc3 =
                        (MY_PI+MY_PI2*MY_PI2)*params[isp][jsp].rotc2;
        if(params[isp][jsp].rotc2 > 0)
                params[isp][jsp].rotc2 = params[jsp][isp].rotc2 =
                                (MY_PI*MY_PIS/2.)*sqrt(params[isp][jsp].rotc2);
        params[isp][jsp].vibc1 = params[jsp][isp].vibc1= atof(words[8]);
        params[isp][jsp].vibc2 = params[jsp][isp].vibc2= atof(words[9]);
      }
    }
  }

  delete [] words;
  fclose(fp);

  // check that params were read for all species
  for (int i = 0; i < nparams; i++) {

    if (params[i][i].diam < 0.0) {
      char str[128];
      snprintf(str,sizeof(str),"Species %s did not appear in VSS parameter file",
              particle->species[i].id);
      error->one(FLERR,str);
    }
  }

  for ( int i = 0; i<nparams; i++) {
    params[i][i].mr = particle->species[i].mass / 2;
    for ( int j = i+1; j<nparams; j++) {
      params[i][j].mr = params[j][i].mr = particle->species[i].mass *
        particle->species[j].mass / (particle->species[i].mass + particle->species[j].mass);

      if(params[i][j].diam < 0) params[i][j].diam = params[j][i].diam =
                                  0.5*(params[i][i].diam + params[j][j].diam);
      if(params[i][j].omega < 0) params[i][j].omega = params[j][i].omega =
                                   0.5*(params[i][i].omega + params[j][j].omega);
      if(params[i][j].tref < 0) params[i][j].tref = params[j][i].tref =
                                  0.5*(params[i][i].tref + params[j][j].tref);
      if(params[i][j].alpha < 0) params[i][j].alpha = params[j][i].alpha =
                                   0.5*(params[i][i].alpha + params[j][j].alpha);

      // relaxation parameters are not averaged: a negative (unset) one
      //   makes rotrel()/vibrel() use the relaxing species' own value

      params[j][i].rotc1 = params[i][j].rotc1;
      params[j][i].rotc2 = params[i][j].rotc2;
      params[j][i].rotc3 = params[i][j].rotc3;
      params[j][i].vibc1 = params[i][j].vibc1;
      params[j][i].vibc2 = params[i][j].vibc2;
    }
  }
}

/* ----------------------------------------------------------------------
   parse up to n=maxwords whitespace-delimited words in line
   store ptr to each word in words and count number of words
------------------------------------------------------------------------- */

int CollideVSS::wordparse(int maxwords, char *line, char **words)
{
  int nwords = 1;
  char * word;

  words[0] = strtok(line," \t\n");
  while ((word = strtok(NULL," \t\n")) != NULL && nwords < maxwords) {
    words[nwords++] = word;
  }
  return nwords;
}

/* ----------------------------------------------------------------------
   return a per-species parameter to caller
------------------------------------------------------------------------- */

double CollideVSS::extract(int isp, int jsp, const char *name)
{
  if (strcmp(name,"diam") == 0) return params[isp][jsp].diam;
  else if (strcmp(name,"omega") == 0) return params[isp][jsp].omega;
  else if (strcmp(name,"tref") == 0) return params[isp][jsp].tref;
  else error->all(FLERR,"Request for unknown parameter from collide");
  return 0.0;
}
