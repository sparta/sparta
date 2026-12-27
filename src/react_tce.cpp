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
#include <string>
#include "react_tce.h"
#include "particle.h"
#include "collide.h"
#include "update.h"
#include "random_xoshiro.h"
#include "comm.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;

enum{NONE,DISCRETE,SMOOTH};
enum{DISSOCIATION,EXCHANGE,IONIZATION,RECOMBINATION};   // other files

/* ---------------------------------------------------------------------- */

ReactTCE::ReactTCE(SPARTA *sparta, int narg, char **arg) :
  ReactBird(sparta, narg, arg)
{
  prob_neg_flag = 0;
  prob_big_index = -1;
  cumprob = NULL;
}

/* ---------------------------------------------------------------------- */

ReactTCE::~ReactTCE()
{
  memory->destroy(cumprob);
}

/* ---------------------------------------------------------------------- */

void ReactTCE::init()
{
  if (!collide || strcmp(collide->style,"vss") != 0)
    error->all(FLERR,"React tce can only be used with collide vss");

  prob_neg_flag = 0;
  prob_big_index = -1;

  ReactBird::init();

  // per-pair list of reactions is at most nlist long

  memory->destroy(cumprob);
  memory->create(cumprob,MAX(nlist,1),"react/tce:cumprob");

  // warn if temperature exponent of any reaction is out of bounds
  //   for the TCE reaction probability

  check_tce_bounds();

  // warn if partial energy cannot give the exact share for some reaction

  if (partialEnergy) check_rotational_share();
}

/* ----------------------------------------------------------------------
   warn once, over all procs, if any invalid TCE reaction probability
     occurred during the run
   called by Finish on all procs at the end of each run
------------------------------------------------------------------------- */

void ReactTCE::end_of_run()
{
  int negflag;
  MPI_Allreduce(&prob_neg_flag,&negflag,1,MPI_INT,MPI_MAX,world);

  // report the lowest-index reaction flagged by any proc

  int mine = (prob_big_index >= 0) ? prob_big_index : nlist;
  int bigindex;
  MPI_Allreduce(&mine,&bigindex,1,MPI_INT,MPI_MIN,world);

  if (comm->me == 0) {
    if (negflag)
      error->warning(FLERR,"Negative TCE reaction probability occurred "
                     "during this run, check reaction file coefficients");
    if (bigindex < nlist) {
      std::string mesg = "TCE reaction probability exceeded 1.0 "
        "during this run, e.g. at reaction " +
        std::string(rlist[bigindex].id) + ": the Arrhenius rates "
        "exceed the collision rate at some collision energies, where the "
        "reactions of those reactants are under-sampled in proportion "
        "to their probabilities; this is independent of timestep and fnum";
      error->warning(FLERR,mesg.c_str());
    }
  }

  prob_neg_flag = 0;
  prob_big_index = -1;
}

/* ---------------------------------------------------------------------- */

int ReactTCE::attempt(Particle::OnePart *ip, Particle::OnePart *jp,
                      double pre_etrans, double pre_erot, double pre_evib,
                      double &post_etotal, int &kspecies)
{
  double pre_etotal,ecc,e_excess,z;
  int inmode,jnmode;
  OneReaction *r;

  Particle::Species *species = particle->species;
  int isp = ip->ispecies;
  int jsp = jp->ispecies;
  double ievib = ip->evib;
  double jevib = jp->evib;

  double pre_ave_rotdof = (species[isp].rotdof + species[jsp].rotdof)/2.0;

  int n = reactions[isp][jsp].n;
  if (n == 0) return 0;
  int *list = reactions[isp][jsp].list;

  // random number to compare to the cumulative reaction probabilities

  double react_prob;
  double random_prob = random->uniform();
  double total_prob = 0.0;
  int isel = -1;
  double ushare = -1.0;      // random number of rotational_share(), drawn once
  double zi = 0.0;
  double zj = 0.0;
  int avei = 0;
  int avej = 0;
  double iTvib = 0.0;
  double jTvib = 0.0;

  // loop over possible reactions for these 2 species

  // pass 1: compute each reaction's probability, capped at 1, and the
  //   cumulative sum cumprob[i] of the pair's capped probabilities
  // select the first reaction whose cumulative probability exceeds
  //   random_prob, unless the sum exceeds 1, see below
  // a skipped reaction contributes 0

  pre_etotal = pre_etrans + pre_erot + pre_evib;

  for (int i = 0; i < n; i++) {
    r = &rlist[list[i]];
    cumprob[i] = total_prob;

    // ignore energetically impossible reactions

    // two options for total energy in TCE model
    // 0: partialEnergy = true: rDOF model
    // 1: partialEnergy = false: TCE: Rotation + Vibration

    // average DOFs participating in the reaction

    if (partialEnergy) {
       ecc = pre_etrans;
       z = r->coeff[0];
       if (pre_ave_rotdof > 0.1)
         ecc += pre_erot*rotational_share(z,pre_ave_rotdof,ushare);
    } else {
       ecc = pre_etotal;
       z = pre_ave_rotdof;
    }

    // Cover cases where coeff[1].neq.coeff[4]

    if (r->coeff[1]>((-1)*r->coeff[4])) e_excess = ecc - r->coeff[1];
    else e_excess = ecc + r->coeff[4];
    if (e_excess <= 0.0) continue;


    if (!partialEnergy) {

       if (collide->vibstyle == SMOOTH) z += (species[isp].vibdof + species[jsp].vibdof)/2.0;
       else if (collide->vibstyle == DISCRETE) {
            inmode = species[isp].nvibmode;
            jnmode = species[jsp].nvibmode;
            //Instantaneous z for diatomic molecules
            if (inmode == 1) {
                // discrete evib = level*boltz*vibtemp, round to nearest
                //   so roundoff does not drop a level
                avei = static_cast<int>
                        (ievib / (update->boltz * species[isp].vibtemp[0]) + 0.5);
                if (avei > 0) zi = 2.0 * avei * log(1.0 / avei + 1.0);
                else zi = 0.0;
            } else if (inmode > 1) {
                if (ievib < 1e-26 ) zi = 0.0; //Low Energy Cut-Off to prevent nan solutions to newtonTvib
                //Instantaneous T for polyatomic
                else {
                  iTvib = newtonTvib(inmode,ievib,species[isp].vibtemp,3000,1e-4,1000);
                  zi = (2 * ievib)/(update->boltz * iTvib);
                }
            } else zi = 0.0;

            if (jnmode == 1) {
                // discrete evib = level*boltz*vibtemp, round to nearest
                //   so roundoff does not drop a level
                avej = static_cast<int>
                        (jevib / (update->boltz * species[jsp].vibtemp[0]) + 0.5);
                if (avej > 0) zj = 2.0 * avej * log(1.0 / avej + 1.0);
                else zj = 0.0;
            } else if (jnmode > 1) {
                if (jevib < 1e-26) zj = 0.0;
                else {
                  jTvib = newtonTvib(jnmode,jevib,species[jsp].vibtemp,3000,1e-4,1000);
                  zj = (2 * jevib)/(update->boltz * jTvib);
                }
            } else zj = 0.0;

            if (isnan(zi) || isnan(zj) || zi < 0 || zj < 0) error->one(FLERR,"Root-Finding Error");
            z += 0.5 * (zi+zj);
       }
    }

    // compute probability of reaction
    // gamma function denominator is non-positive if the temperature
    //   exponent is below the TCE bound, then it is clamped to 1.0e-6
    //   and the reaction rate is incorrect, warned about at init by
    //   ReactBird::check_tce_bounds()

    switch (r->type) {
    case DISSOCIATION:
    case IONIZATION:
    case EXCHANGE:
      {
        react_prob = r->coeff[2] * tgamma(z+2.5-r->coeff[5]) / MAX(1.0e-6,tgamma(z+r->coeff[3]+1.5)) *
          pow(ecc-r->coeff[1],r->coeff[3]-1+r->coeff[5]) *
          pow(1.0-r->coeff[1]/ecc,z+1.5-r->coeff[5]);
        break;
      }

    case RECOMBINATION:
      {
        // skip if no 3rd particle chosen by Collide::collisions()
        //   this includes effect of boost factor to skip recomb reactions
        // check if this recomb reaction is the same one
        //   that the 3rd particle species maps to, else skip it
        // this effectively skips all recombinations reactions
        //   if selected a 3rd particle species that matches none of them
        // scale probability by boost factor to restore correct stats

        if (recomb_species < 0) continue;
        int *sp2recomb = reactions[isp][jsp].sp2recomb;
        if (sp2recomb[recomb_species] != list[i]) continue;

        react_prob = recomb_boost * recomb_density * r->coeff[2] *
          tgamma(z+2.5-r->coeff[5]) / MAX(1.0e-6,tgamma(z+r->coeff[3]+1.5)) *
          pow(ecc-r->coeff[1],r->coeff[3]-1+r->coeff[5]) *  // extended to general recombination case with non-zero activation energy
          pow(1.0-r->coeff[1]/ecc,z+1.5-r->coeff[5]);
        break;
      }

    default:
      error->one(FLERR,"Unknown outcome in reaction");
      break;
    }

    // a reaction probability above 1 is outside the TCE model, it can
    //   occur where the Arrhenius rate exceeds the collision rate,
    //   cap it at 1
    // if the summed probability of the pair's reactions exceeds 1,
    //   the collision always reacts, see pass 2
    // the probability is per collision, so it does not depend on
    //   timestep or fnum, only on the reaction coefficients and ecc
    // only record it here, end_of_run() warns once over all procs

    if (react_prob < 0.0) prob_neg_flag = 1;
    int capped = 0;
    if (react_prob > 1.0) {
      react_prob = 1.0;
      capped = 1;
    }
    double before = total_prob;
    total_prob += react_prob;
    cumprob[i] = total_prob;
    if ((capped || (before <= 1.0 && total_prob > 1.0)) &&
        (prob_big_index < 0 || list[i] < prob_big_index))
      prob_big_index = list[i];

    if (isel < 0 && total_prob > random_prob) isel = i;
  }

  // pass 2: if the summed probability exceeds 1, the collision reacts with
  //   probability 1 and each reaction is selected in proportion to its
  //   probability, so the outcome does not depend on the order in which
  //   reactions are listed in the reaction file
  // else pass 1 already selected with the same random number

  if (total_prob > 1.0) {
    double target = random_prob*total_prob;
    isel = -1;
    double prev = 0.0;
    for (int i = 0; i < n; i++) {
      if (cumprob[i] > prev) isel = i;   // round-off fallback: last live one
      if (cumprob[i] > target) break;
      prev = cumprob[i];
    }
  }

  if (isel < 0) return 0;

  // selected reaction occurs
  // reset species of I,J and optional K to product species
  // J particle is destroyed in recombination reaction, set species = -1
  // K particle can be created in a dissociation or ionization reaction,
  //   set its kspecies, parent will create it
  // important NOTE:
  //   does not matter what order I,J reactants are in compared
  //     to order the reactants are listed in the reaction file
  //   for two reasons:
  //   a) list of N possible reactions above includes all reactions
  //      that I,J species are in, regardless of order
  //   b) properties of pre-reaction state are stored in precoln:
  //      computed by setup_collision()
  //      used by perform_collision() after reaction has taken place
  //      precoln only stores combined properties of I,J
  //      nothing that is I-specific or J-specific

  r = &rlist[list[isel]];
  tally_reactions[list[isel]]++;

  // with compute_chem_rates the reaction is tallied but not performed

  if (computeChemRates) return 0;

  ip->ispecies = r->products[0];

  switch (r->type) {
  case DISSOCIATION:
  case IONIZATION:
  case EXCHANGE:
    {
      jp->ispecies = r->products[1];
      break;
    }
  case RECOMBINATION:
    {
      // always destroy 2nd reactant species

      jp->ispecies = -1;
      break;
    }
  }

  if (r->nproduct > 2) kspecies = r->products[2];
  else kspecies = -1;

  post_etotal = pre_etotal + r->coeff[4];

  // return reaction from 1 to N

  return list[isel] + 1;
}

/* ---------------------------------------------------------------------- */

double ReactTCE::bird_Evib(int nmode, double Tvib,
                            double vibtemp[],
                            double Evib)
{
  // Comutes f for Newton's search method outlined in newtonTvib()

  double f = -Evib;
  double kb = update->boltz;

  for (int i = 0; i < nmode; i++) {
    const double vti = vibtemp[i];
    f += (((kb*vti)/(exp(vti/Tvib)-1)));
  }

  return f;
}

/* ---------------------------------------------------------------------- */

double ReactTCE::bird_dEvib(int nmode, double Tvib, double vibtemp[])
{
  // Comutes df for Newton's search method

  double df = 0.0;
  double kb = update->boltz;

  for (int i = 0; i < nmode; i++) {
    const double vti = vibtemp[i];
    const double vti2 = vti * vti;
    const double Tvib2 = Tvib * Tvib;
    const double k1 = vti/Tvib;
    const double ek1 = exp(k1);
    const double k2 = ek1 - 1.0;
    const double k22 = k2 * k2;
    df += (vti2*kb*ek1)/(Tvib2*k22);
  }

  return df;
}

/* ---------------------------------------------------------------------- */

double ReactTCE::newtonTvib(int nmode, double Evib, double vibTemp[],
               double Tvib0,
               double tol,
               int nmax)
{
  // Function for converting vibrational energy to vibrational temperature
  // Computes Tvib assuming the vibrational energy levels occupy a simple harmonic oscillator (SHO) spacing
  // Search for Tvib begins at some initial value "Tvib0" until the search reaches a tolerance level "tol"

  double f;
  double df;
  double Tvib, Tvib_prev;
  double err;
  int i;

  // Uses Newton's method to solve for a vibrational temperature given a
  // distribution of vibrational energy levels

  // f and df are computed for Newton's search

  f = bird_Evib(nmode,Tvib0,vibTemp,Evib);
  df = bird_dEvib(nmode,Tvib0,vibTemp);

  // Update guess for Tvib and compute error

  Tvib = Tvib0 - (f/df);
  err = fabs(Tvib-Tvib0);

  i = 2;

  // Continue to search for Tvib until the error is greater than the tolerance:

  while((err >= tol) && (i <= nmax))
  {
    Tvib_prev = Tvib;

    f = bird_Evib(nmode,Tvib,vibTemp,Evib);
    df = bird_dEvib(nmode,Tvib,vibTemp);

    Tvib = Tvib_prev-(f/df);
    err = fabs(Tvib-Tvib_prev);

    i++;
  }

  return Tvib;
}
