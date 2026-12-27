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
#include "react_tce_qk.h"
#include "update.h"
#include "collide.h"
#include "random_xoshiro.h"
#include "comm.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;

enum{DISSOCIATION,EXCHANGE,IONIZATION,RECOMBINATION};   // other files
enum{ARRHENIUS,QUANTUM};                                // other files

/* ---------------------------------------------------------------------- */

ReactTCEQK::ReactTCEQK(SPARTA *sparta, int narg, char **arg) :
  ReactBird(sparta, narg, arg)
{
  prob_neg_flag = 0;
  prob_big_index = -1;
}

/* ----------------------------------------------------------------------
   warn once, over all procs, if a TCE reaction probability was negative
     or exceeded 1 during the run, same as ReactTCE::end_of_run()
   called by Finish on all procs at the end of each run
------------------------------------------------------------------------- */

void ReactTCEQK::end_of_run()
{
  int negflag;
  MPI_Allreduce(&prob_neg_flag,&negflag,1,MPI_INT,MPI_MAX,world);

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
        "TCE reactions of those reactants are under-sampled in proportion "
        "to their probabilities; this is independent of timestep and fnum";
      error->warning(FLERR,mesg.c_str());
    }
  }

  prob_neg_flag = 0;
  prob_big_index = -1;
}

/* ---------------------------------------------------------------------- */

void ReactTCEQK::init()
{
  if (!collide || strcmp(collide->style,"vss") != 0)
    error->all(FLERR,"React tce/qk can only be used with collide vss");

  ReactBird::init();

  prob_neg_flag = 0;
  prob_big_index = -1;

  // do not allow recombination reactions for now

  for (int i = 0; i < nlist; i++)
    if (rlist[i].active && rlist[i].type == RECOMBINATION)
      error->all(FLERR,
                 "React tce/qk does not currently support recombination reactions");

  // do not allow ionization reactions, attempt_tce() and attempt_qk()
  //   only handle dissociation and exchange

  for (int i = 0; i < nlist; i++)
    if (rlist[i].active && rlist[i].type == IONIZATION)
      error->all(FLERR,
                 "React tce/qk does not currently support ionization reactions");

  if (computeChemRates)
    error->all(FLERR,
               "React tce/qk does not currently support the 'react_modify compute_chem_rates' option");

  // the TCE reactions always use the partial energy (rDOF) model,
  //   so tell the user if react_modify partial_energy no is ignored

  if (!partialEnergy) {
    error->warning(FLERR,"React tce/qk always uses the partial energy TCE "
                   "model, react_modify partial_energy no is ignored");
    partialEnergy = 1;
  }

  // warn if temperature exponent of any TCE reaction is out of bounds

  check_tce_bounds();

  // warn if partial energy cannot give the exact share for some reaction

  check_rotational_share();
}

/* ---------------------------------------------------------------------- */

int ReactTCEQK::attempt(Particle::OnePart *ip, Particle::OnePart *jp,
                        double pre_etrans, double pre_erot, double pre_evib,
                        double &post_etotal, int &kspecies)
{
  int isp = ip->ispecies;
  int jsp = jp->ispecies;

  int n = reactions[isp][jsp].n;
  if (n == 0) return 0;
  int *list = reactions[isp][jsp].list;

  double pre_etotal = pre_etrans + pre_erot + pre_evib;

  // TCE (ARRHENIUS) reactions of these 2 species share one random number
  //   and a cumulative sum of their probabilities, each capped at 1,
  //   so each is sampled with its own probability independent of the
  //   order the reactions are listed, as in ReactTCE
  // QK reactions are attempted in list order with their own random numbers
  // if the summed TCE probability exceeds 1, the TCE reactions are
  //   selected in proportion to their probabilities: the threshold is
  //   random_prob * total; total is only needed, and computed, once the
  //   cumulative sum first exceeds random_prob, so collisions that do not
  //   react with a TCE reaction cost no extra work and, when the sum does
  //   not exceed 1, selection is the same as without the cap
  // ushare = random number of rotational_share(), drawn at most once
  //   per collision, so a TCE probability evaluated twice is the same

  double random_prob = random->uniform();
  double tce_cum = 0.0;
  double scale = -1.0;          // max(1,total TCE probability), < 0 = unknown
  double ushare = -1.0;

  for (int i = 0; i < n; i++) {
    OneReaction *r = &rlist[list[i]];
    if (!energetic(r,pre_etotal)) continue;

    if (r->style == ARRHENIUS) {
      double p = tce_prob(ip,jp,r,pre_etrans,pre_erot,ushare);
      if (p < 0.0) prob_neg_flag = 1;
      int capped = 0;
      if (p > 1.0) {
        p = 1.0;
        capped = 1;
      }
      double before = tce_cum;
      tce_cum += p;

      if (scale < 0.0 && tce_cum > random_prob) {
        double total = tce_cum;
        for (int j = i+1; j < n; j++) {
          OneReaction *rj = &rlist[list[j]];
          if (rj->style != ARRHENIUS || !energetic(rj,pre_etotal)) continue;
          double pj = tce_prob(ip,jp,rj,pre_etrans,pre_erot,ushare);
          if (pj > 1.0) pj = 1.0;
          total += pj;
        }
        scale = (total > 1.0) ? total : 1.0;
        if (total > 1.0 && (prob_big_index < 0 || list[i] < prob_big_index))
          prob_big_index = list[i];
      }
      if ((capped || (before <= 1.0 && tce_cum > 1.0)) &&
          (prob_big_index < 0 || list[i] < prob_big_index))
        prob_big_index = list[i];

      if (scale > 0.0 && tce_cum > random_prob*scale) {
        ip->ispecies = r->products[0];
        jp->ispecies = r->products[1];
        post_etotal = pre_etotal + r->coeff[4];
        if (r->nproduct > 2) kspecies = r->products[2];
        else kspecies = -1;
        tally_reactions[list[i]]++;
        return list[i] + 1;
      }

    } else if (r->style == QUANTUM) {
      if (attempt_qk(ip,jp,r,pre_etrans,pre_erot,pre_evib,
                     post_etotal,kspecies)) {
        tally_reactions[list[i]]++;
        return list[i] + 1;
      }
    }
  }

  // no reaction performed

  return 0;
}

/* ----------------------------------------------------------------------
   top-level screen of energetically impossible reactions, using the
     total collision energy, as ReactTCE::attempt() does
------------------------------------------------------------------------- */

int ReactTCEQK::energetic(OneReaction *r, double pre_etotal)
{
  double e_excess;
  if (r->coeff[1] > -r->coeff[4]) e_excess = pre_etotal - r->coeff[1];
  else e_excess = pre_etotal + r->coeff[4];
  return (e_excess > 0.0);
}

/* ---------------------------------------------------------------------- */

double ReactTCEQK::tce_prob(Particle::OnePart *ip, Particle::OnePart *jp,
                            OneReaction *r, double pre_etrans,
                            double pre_erot, double &ushare)
{
  // TCE probability of reaction r for this collision, uncapped,
  //   0.0 if energetically impossible; no side effects other than
  //   drawing ushare once, see ReactTCEQK::attempt()

  Particle::Species *species = particle->species;
  int isp = ip->ispecies;
  int jsp = jp->ispecies;

  double pre_ave_rotdof = (species[isp].rotdof + species[jsp].rotdof)/2.;

  // share of the pair's rotational energy, see ReactBird::rotational_share()

  double ecc = pre_etrans;
  if (pre_ave_rotdof > 0.1)
    ecc += pre_erot*rotational_share(r->coeff[0],pre_ave_rotdof,ushare);

  double e_excess;
  if (r->coeff[1] > -r->coeff[4]) e_excess = ecc - r->coeff[1];
  else e_excess = ecc + r->coeff[4];
  if (e_excess <= 0.0) return 0.0;

  // same TCE expression as ReactTCE::attempt() with z = coeff[0],
  //   consistent with coeff normalization in ReactBird::init()

  double z = r->coeff[0];

  switch (r->type) {
  case DISSOCIATION:
  case EXCHANGE:
    return r->coeff[2] * tgamma(z+2.5-r->coeff[5]) /
      MAX(1.0e-6,tgamma(z+r->coeff[3]+1.5)) *
      pow(ecc-r->coeff[1],r->coeff[3]-1+r->coeff[5]) *
      pow(1.0-r->coeff[1]/ecc,z+1.5-r->coeff[5]);

  default:
    error->one(FLERR,"Unknown outcome in reaction");
    break;
  }

  return 0.0;
}

/* ---------------------------------------------------------------------- */

int ReactTCEQK::attempt_qk(Particle::OnePart *ip, Particle::OnePart *jp,
                           OneReaction * r,
                           double pre_etrans, double pre_erot, double pre_evib,
                           double &post_etotal, int &kspecies)
{
  double prob,evib,inverse_kT;
  int iv,ilevel,maxlev,limlev;
  int mspec,aspec;

  Particle::Species *species = particle->species;
  int isp = ip->ispecies;
  int jsp = jp->ispecies;

  double pre_ave_rotdof = (species[isp].rotdof + species[jsp].rotdof)/2.0;

  double omega = collide->extract(isp,jsp,"omega");

  // probablity to compare to reaction probability

  double react_prob = 0.0;
  double random_prob = random->uniform();

  double pre_etotal = pre_etrans + pre_erot + pre_evib;

  double ecc = pre_etrans;
  if (pre_ave_rotdof > 0.1) ecc += pre_erot*r->coeff[0]/pre_ave_rotdof;

  double e_excess;
  if (r->coeff[1] > -r->coeff[4]) e_excess = ecc - r->coeff[1];
  else e_excess = ecc + r->coeff[4];
  if (e_excess <= 0.0) return 0;

  // compute probability of reaction
  // QK model uses vibrational state of the molecule
  // use R1 (dissociating species) if it vibrates, else the other reactant
  // R1 may be either I or J since reaction list includes both orders

  Particle::OnePart *mp = ip;
  Particle::OnePart *op = jp;
  if (ip->ispecies != r->reactants[0]) {
    mp = jp;
    op = ip;
  }
  if (species[mp->ispecies].vibtemp[0] <= 0.0) mp = op;
  int msp = mp->ispecies;
  if (species[msp].vibtemp[0] <= 0.0) return 0;

  inverse_kT = 1.0 / (update->boltz * species[msp].vibtemp[0]);

  switch (r->type) {
  case DISSOCIATION:
    {
      ecc = pre_etrans + mp->evib;
      maxlev = static_cast<int> (ecc * inverse_kT);
      limlev = static_cast<int> (fabs(r->coeff[1]) * inverse_kT);
      if (maxlev > limlev) react_prob = 1.0;
      break;
    }
  case EXCHANGE:
    {
      if (r->coeff[4] < 0.0 && species[msp].rotdof > 0) {

        // endothermic reaction

        ecc = pre_etrans + mp->evib;
        maxlev = static_cast<int> (ecc * inverse_kT);
        if (ecc > r->coeff[1]) {

          // PROB is the probability ratio of eqn (5.61)

          prob = 0.0;
          do {
            iv =  static_cast<int> (random->uniform()*(maxlev+0.99999999));
            evib = static_cast<double> (iv / inverse_kT);
            if (evib < ecc) prob = pow(1.0-evib/ecc,1.5-omega);
            else prob = 0.0;
          } while (random->uniform() > prob);

          ilevel = static_cast<int> (fabs(r->coeff[4]) * inverse_kT);
          if (iv >= ilevel) react_prob = 1.0;
        }

       } else if (r->coeff[4] > 0.0 && species[msp].rotdof > 0) {

        ecc = pre_etrans + mp->evib;

        // mspec = post-collision species of the particle
        // aspec = post-collision species of the atom

        mspec = r->products[0];
        aspec = r->products[1];

        if (species[mspec].rotdof < 2.0)  {
          mspec = r->products[1];
            aspec = r->products[0];
        }

        // potential post-collision energy
        // trial levels are on the vibrational ladder of the product molecule

        if (species[mspec].vibtemp[0] <= 0.0) return 0;

        ecc += r->coeff[4];
        maxlev = static_cast<int>
          (ecc / (update->boltz * species[mspec].vibtemp[0]));
        do {
          iv = random->uniform()*(maxlev+0.99999999);
          evib = static_cast<double>
            (iv * update->boltz*species[mspec].vibtemp[0]);
          if (evib < ecc) prob = pow(1.0-evib/ecc,1.5 - r->coeff[6]);
          else prob = 0.0;
        } while (random->uniform() > prob);

        ilevel = static_cast<int>
          (fabs(r->coeff[4]/update->boltz/species[mspec].vibtemp[0]));
        if (iv >= ilevel) react_prob = 1.0;
      }

      break;
    }

  default:
    error->one(FLERR,"Unknown outcome in reaction");
    break;
  }

  // test against random number to see if this reaction occurs
  // if it does, reset species of I,J and optional K to product species
  // important NOTE:
  //   does not matter what order I,J reactants are in compared
  //     to order the reactants are listed in the reaction file
  //   for two reasons:
  //   a) list of N possible reactions above includes all reactions
  //      that I,J species are in, regardless of order
  //   b) properties of pre-reaction state, stored in precoln,
  //      as computed by setup_collision(),
  //      and used by perform_collision() after reaction has taken place,
  //      only store combined properties of I,J,
  //      nothing that is I-specific or J-specific

  if (react_prob > random_prob) {
    ip->ispecies = r->products[0];
    jp->ispecies = r->products[1];

    post_etotal = pre_etotal + r->coeff[4];
    if (r->nproduct > 2) kspecies = r->products[2];
    else kspecies = -1;

    return 1;
  }

  return 0;
}
