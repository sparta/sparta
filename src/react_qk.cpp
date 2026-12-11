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
#include "react_qk.h"
#include "update.h"
#include "particle.h"
#include "collide.h"
#include "random_knuth.h"
#include "math_const.h"
#include "error.h"

using namespace SPARTA_NS;
using namespace MathConst;

enum{DISSOCIATION,EXCHANGE,IONIZATION,RECOMBINATION};   // other files

/* ---------------------------------------------------------------------- */

ReactQK::ReactQK(SPARTA *sparta, int narg, char **arg) :
  ReactBird(sparta, narg, arg) {}

/* ---------------------------------------------------------------------- */

void ReactQK::init()
{
  if (!collide || strcmp(collide->style,"vss") != 0)
    error->all(FLERR,"React qk can only be used with collide vss");

  ReactBird::init();

  // do not allow recombination reactions for now

  for (int i = 0; i < nlist; i++)
    if (rlist[i].active && rlist[i].type == RECOMBINATION)
      error->all(FLERR,
                 "React qk does not currently support recombination reactions");

  // do not allow ionization reactions, attempt() has no model for them

  for (int i = 0; i < nlist; i++)
    if (rlist[i].active && rlist[i].type == IONIZATION)
      error->all(FLERR,
                 "React qk does not currently support ionization reactions");

  if (computeChemRates)
    error->all(FLERR,
               "React qk does not currently support the 'react_modify compute_chem_rates' option");
}

/* ---------------------------------------------------------------------- */

int ReactQK::attempt(Particle::OnePart *ip, Particle::OnePart *jp,
                     double pre_etrans, double pre_erot, double pre_evib,
                     double &post_etotal, int &kspecies)
{
  double pre_etotal,ecc,e_excess;
  double prob,evib,inverse_kT,inverse_kT_post;
  int iv,ilevel,maxlev,limlev;
  int mspec,aspec;
  OneReaction *r;

  Particle::Species *species = particle->species;
  int isp = ip->ispecies;
  int jsp = jp->ispecies;

  double pre_ave_rotdof = (species[isp].rotdof + species[jsp].rotdof)/2.0;

  double omega = collide->extract(isp,jsp,"omega");

  int n = reactions[isp][jsp].n;
  if (n == 0) return 0;
  int *list = reactions[isp][jsp].list;

  // probablity to compare to reaction probability

  double react_prob = 0.0;
  double random_prob = random->uniform();

  // loop over possible reactions for these 2 species

  for (int i = 0; i < n; i++) {
    r = &rlist[list[i]];

    // ignore energetically impossible reactions

    pre_etotal = pre_etrans + pre_erot + pre_evib;

    // post-collision energy would be <= 0 if Ea < -coeff[4] in the input file

    if (pre_etotal + r->coeff[4] <= 0.0) continue;

    ecc = pre_etrans;
    if (pre_ave_rotdof > 0.1) ecc += pre_erot*r->coeff[0]/pre_ave_rotdof;

    e_excess = ecc - r->coeff[1];
    if (e_excess <= 0.0) continue;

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
    if (species[msp].vibtemp[0] <= 0.0) continue;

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

            // sample a vibrational level with Larsen-Borgnakke,
            //   accept it with probability prob, as in CollideVSS

            prob = 0.0;
            do {
              iv =  static_cast<int> (random->uniform()*(maxlev+0.99999999));
              evib = static_cast<double> (iv / inverse_kT);
              if (evib < ecc) prob = pow(1.0-evib/ecc,1.5-omega);
              else prob = 0.0;
            } while (prob < random->uniform());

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

          // post-collision energy
          // sample a vibrational level of the product molecule
          //   with Larsen-Borgnakke, as in CollideVSS

          ecc += r->coeff[4];
          inverse_kT_post = 1.0 / (update->boltz*species[mspec].vibtemp[0]);
          maxlev = static_cast<int> (ecc * inverse_kT_post);
          do {
            iv = random->uniform()*(maxlev+0.99999999);
            evib = static_cast<double> (iv / inverse_kT_post);
            if (evib < ecc) prob = pow(1.0-evib/ecc,1.5 - r->coeff[6]);
            else prob = 0.0;
          } while (prob < random->uniform());

          ilevel = static_cast<int> (r->coeff[4] * inverse_kT_post);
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
      tally_reactions[list[i]]++;
      ip->ispecies = r->products[0];
      jp->ispecies = r->products[1];

      post_etotal = pre_etotal + r->coeff[4];
      if (r->nproduct > 2) kspecies = r->products[2];
      else kspecies = -1;

      // return reaction from 1 to N

      return list[i] + 1;
    }
  }

  // no reaction performed

  return 0;
}
