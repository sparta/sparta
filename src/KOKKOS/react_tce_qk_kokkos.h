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

#ifdef REACT_CLASS

ReactStyle(tce/qk/kk,ReactTCEQKKokkos)

#else

#ifndef SPARTA_REACT_TCE_QK_KOKKOS_H
#define SPARTA_REACT_TCE_QK_KOKKOS_H

#include "math.h"
#include "react_bird_kokkos.h"
#include "kokkos_type.h"

namespace SPARTA_NS {

class ReactTCEQKKokkos : public ReactBirdKokkos {
 public:
  ReactTCEQKKokkos(class SPARTA *, int, char **);
  ReactTCEQKKokkos(class SPARTA* sparta) : ReactBirdKokkos(sparta) {copy = 1;}
  void init();
  int attempt(Particle::OnePart *, Particle::OnePart *,
              double, double, double, double &, int &) {return 0;}

  enum{DISSOCIATION,EXCHANGE,IONIZATION,RECOMBINATION};   // reaction types
  enum{ARRHENIUS,QUANTUM};                                // reaction styles

/* ----------------------------------------------------------------------
   TCE probability of ARRHENIUS reaction r for this collision, uncapped,
     0.0 if energetically impossible, mirrors ReactTCEQK::tce_prob()
   draws at most the one random number ushare of rotational_share_kk(),
     shared by all reactions of the collision, so a second evaluation
     gives the same value
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
double tce_prob_kk(const OneReactionKokkos *r, double pre_etrans,
                   double pre_erot, double pre_ave_rotdof, double &ushare,
                   rand_type &rand_gen) const
{
  double ecc = pre_etrans;
  if (pre_ave_rotdof > 0.1)
    ecc += pre_erot*rotational_share_kk(r->d_coeff[0],pre_ave_rotdof,
                                        ushare,rand_gen);
  double e_excess;
  if (r->d_coeff[1] > -r->d_coeff[4]) e_excess = ecc - r->d_coeff[1];
  else e_excess = ecc + r->d_coeff[4];
  if (e_excess <= 0.0) return 0.0;

  switch (r->type) {
  case DISSOCIATION:
  case EXCHANGE:
    {
      const double z = r->d_coeff[0];
      const double eta = r->d_coeff[3];
      const double omega = r->d_coeff[5];
      return r->d_coeff[2] *
        tgamma(z+2.5-omega) / MAX(1.0e-6,tgamma(z+eta+1.5)) *
        pow(ecc-r->d_coeff[1],eta-1.0+omega) *
        pow(1.0-r->d_coeff[1]/ecc,z+1.5-omega);
    }
  default:
    Kokkos::abort("ReactTCEQKKokkos: Unknown outcome in reaction\n");
    break;
  }
  return 0.0;
}

/* ----------------------------------------------------------------------
   top-level screen of energetically impossible reactions (total energy),
     mirrors ReactTCEQK::energetic()
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
int energetic_kk(const OneReactionKokkos *r, double pre_etotal) const
{
  if (r->d_coeff[1] > -r->d_coeff[4]) return (pre_etotal - r->d_coeff[1] > 0.0);
  return (pre_etotal + r->d_coeff[4] > 0.0);
}

/* ----------------------------------------------------------------------
   hybrid TCE/QK reaction attempt, device version
   mirrors ReactTCEQK::attempt(): the ARRHENIUS reactions share one random
     number and a cumulative sum of their probabilities, each capped at 1,
     selected in proportion if the sum exceeds 1; each QUANTUM reaction is
     attempted in list order with its own random numbers
   a TCE probability < 0 or > 1 is flagged for the once-per-run host
     warning as in ReactTCEKokkos, the atomics run only for such a reaction
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
int attempt_kk(Particle::OnePart *ip, Particle::OnePart *jp,
         double pre_etrans, double pre_erot, double pre_evib,
         double &post_etotal, int &kspecies,
         int & /*recomb_species*/, double & /*recomb_density*/,
         const t_species_1d_const &d_species) const
{
  const int isp = ip->ispecies;
  const int jsp = jp->ispecies;

  const int n = d_reactions(isp,jsp).n;
  if (n == 0) return 0;
  auto& d_list = d_reactions(isp,jsp).d_list;

  const double pre_ave_rotdof = (d_species[isp].rotdof + d_species[jsp].rotdof)/2.0;
  const double omega = d_omega(isp,jsp);
  const double pre_etotal = pre_etrans + pre_erot + pre_evib;

  rand_type rand_gen = rand_pool.get_state();

  // single random number and capped cumulative probability of the TCE
  //   reactions; scale = max(1,total TCE probability), computed only once
  //   the cumulative sum first exceeds the random number, < 0 = unknown

  double tce_cum = 0.0;
  const double tce_random_prob = rand_gen.drand();
  double scale = -1.0;
  double ushare = -1.0;

  for (int i = 0; i < n; i++) {
    OneReactionKokkos *r = &d_rlist[d_list[i]];

    // top-level energetic-possibility screen (uses total energy)

    if (!energetic_kk(r,pre_etotal)) continue;

    int fired = 0;

    if (r->style == ARRHENIUS) {
      double p = tce_prob_kk(r,pre_etrans,pre_erot,pre_ave_rotdof,ushare,rand_gen);
      if (p < 0.0) Kokkos::atomic_or(&d_prob_warn(),1);
      int capped = 0;
      if (p > 1.0) {
        p = 1.0;
        capped = 1;
      }
      const double before = tce_cum;
      tce_cum += p;

      if (scale < 0.0 && tce_cum > tce_random_prob) {
        double total = tce_cum;
        for (int j = i+1; j < n; j++) {
          const OneReactionKokkos *rj = &d_rlist[d_list[j]];
          if (rj->style != ARRHENIUS || !energetic_kk(rj,pre_etotal)) continue;
          double pj = tce_prob_kk(rj,pre_etrans,pre_erot,pre_ave_rotdof,
                                  ushare,rand_gen);
          if (pj > 1.0) pj = 1.0;
          total += pj;
        }
        scale = (total > 1.0) ? total : 1.0;
        if (total > 1.0) {
          Kokkos::atomic_or(&d_prob_warn(),2);
          Kokkos::atomic_max(&d_prob_big(),nlist - d_list[i]);
        }
      }
      if (capped || (before <= 1.0 && tce_cum > 1.0)) {
        Kokkos::atomic_or(&d_prob_warn(),2);
        Kokkos::atomic_max(&d_prob_big(),nlist - d_list[i]);
      }

      if (scale > 0.0 && tce_cum > tce_random_prob*scale) fired = 1;

    } else {

      // QK reactions draw their own random number

      const double random_prob = rand_gen.drand();

      double react_prob = 0.0;
      double ecc2 = pre_etrans;
      if (pre_ave_rotdof > 0.1) ecc2 += pre_erot*r->d_coeff[0]/pre_ave_rotdof;
      double e_excess;
      if (r->d_coeff[1] > -r->d_coeff[4]) e_excess = ecc2 - r->d_coeff[1];
      else e_excess = ecc2 + r->d_coeff[4];

      if (e_excess > 0.0) {

        // QK model uses vibrational state of the molecule
        // use R1 (dissociating species) if it vibrates, else the other reactant
        // R1 may be either I or J since reaction list includes both orders
        // if neither vibrates, no reaction (mirrors ReactTCEQK::attempt_qk())

        Particle::OnePart *mp = ip;
        Particle::OnePart *op = jp;
        if (ip->ispecies != r->d_reactants[0]) {
          mp = jp;
          op = ip;
        }
        if (d_species[mp->ispecies].vibtemp[0] <= 0.0) mp = op;
        const int msp = mp->ispecies;
        const double inverse_kT = (d_species[msp].vibtemp[0] > 0.0) ?
          1.0 / (boltz * d_species[msp].vibtemp[0]) : 0.0;
        int iv = 0,ilevel,maxlev,limlev;
        double eccq;
        if (d_species[msp].vibtemp[0] > 0.0) {
          switch (r->type) {
          case DISSOCIATION:
            {
              eccq = pre_etrans + mp->evib;
              maxlev = static_cast<int> (eccq * inverse_kT);
              limlev = static_cast<int> (fabs(r->d_coeff[1]) * inverse_kT);
              if (maxlev > limlev) react_prob = 1.0;
              break;
            }
          case EXCHANGE:
            {
              if (r->d_coeff[4] < 0.0 && d_species[msp].rotdof > 0) {
                eccq = pre_etrans + mp->evib;
                maxlev = static_cast<int> (eccq * inverse_kT);
                if (eccq > r->d_coeff[1]) {
                  // sample into a local prob, not react_prob: react_prob feeds
                  //   the "fired" test below, and a rejected draw must not leave
                  //   a fractional value in it.  Mirrors ReactTCEQK::attempt()
                  double prob = 0.0;
                  do {
                    iv = static_cast<int> (rand_gen.drand()*(maxlev+0.99999999));
                    double evib = static_cast<double> (iv / inverse_kT);
                    if (evib < eccq) prob = pow(1.0-evib/eccq,1.5-omega);
                    else prob = 0.0;
                  } while (rand_gen.drand() > prob);
                  ilevel = static_cast<int> (fabs(r->d_coeff[4]) * inverse_kT);
                  if (iv >= ilevel) react_prob = 1.0;
                }
              } else if (r->d_coeff[4] > 0.0 && d_species[msp].rotdof > 0) {
                eccq = pre_etrans + mp->evib;
                int mspec = r->d_products[0];
                if (d_species[mspec].rotdof < 2.0) mspec = r->d_products[1];
                eccq += r->d_coeff[4];

                // trial levels are on the vibrational ladder of the product

                if (d_species[mspec].vibtemp[0] <= 0.0) continue;
                maxlev = static_cast<int> (eccq / (boltz*d_species[mspec].vibtemp[0]));
                double prob = 0.0;
                do {
                  iv = rand_gen.drand()*(maxlev+0.99999999);
                  double evib = static_cast<double> (iv * boltz*d_species[mspec].vibtemp[0]);
                  if (evib < eccq) prob = pow(1.0-evib/eccq,1.5 - r->d_coeff[6]);
                  else prob = 0.0;
                } while (rand_gen.drand() > prob);
                ilevel = static_cast<int> (fabs(r->d_coeff[4]/boltz/d_species[mspec].vibtemp[0]));
                if (iv >= ilevel) react_prob = 1.0;
              }
              break;
            }
          default:
            Kokkos::abort("ReactTCEQKKokkos: Unknown outcome in reaction\n");
            break;
          }
        }
        if (react_prob > random_prob) fired = 1;
      }
    }

    if (fired) {
      Kokkos::atomic_inc(&d_tally_reactions[d_list[i]]);
      ip->ispecies = r->d_products[0];
      jp->ispecies = r->d_products[1];
      post_etotal = pre_etotal + r->d_coeff[4];
      if (r->nproduct > 2) kspecies = r->d_products[2];
      else kspecies = -1;
      rand_pool.free_state(rand_gen);
      return d_list[i] + 1;
    }
  }

  rand_pool.free_state(rand_gen);
  return 0;
}

 protected:
  double boltz;
  DAT::t_float_2d d_omega;     // VSS omega for each species pair
};

}

#endif
#endif
