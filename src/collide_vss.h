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

#ifdef COLLIDE_CLASS

CollideStyle(vss,CollideVSS)

#else

#ifndef SPARTA_COLLIDE_VSS_H
#define SPARTA_COLLIDE_VSS_H

#include "collide.h"
#include "particle.h"

namespace SPARTA_NS {

class CollideVSS : public Collide {
 public:
  CollideVSS(class SPARTA *, int, char **);
  virtual ~CollideVSS();
  virtual void init();

  double vremax_init(int, int);
  virtual double attempt_collision(int, int, double);
  double attempt_collision(int, int, int, double);
  virtual int test_collision(int, int, int, Particle::OnePart *,
                             Particle::OnePart *);
  virtual void setup_collision(Particle::OnePart *, Particle::OnePart *);
  virtual int perform_collision(Particle::OnePart *&, Particle::OnePart *&,
                                Particle::OnePart *&);
  double extract(int, int, const char *);
  void ambi_product_levels(Particle::OnePart *, int);

  struct State {      // two-particle state
    double vr2;
    double vr;
    double imass,jmass;
    double ave_rotdof;
    double ave_vibdof;
    double ave_dof;
    double etrans;
    double erot;
    double evib;
    double eelec;
    double eexchange;
    double eint;
    double etotal;
    double ucmf;
    double vcmf;
    double wcmf;

    // levels the reacting disposal drew for a product with no custom
    // storage: in ambipolar runs, the product written into the electron's
    // elist slot by a dissociative recombination (e + AB+ -> A + B).  The
    // ambipolar collision loop writes them into the particle that slot
    // becomes (ambi_product_levels).  nc_p = NULL if there is none.
    Particle::OnePart *nc_p;
    int nc_elec;                       // electronic state, -1 if not drawn
    double nc_eelec;                   // its energy
    int nc_nvib;                       // # of vibrational modes drawn (vibdof > 2)
    int nc_vib[Particle::MAXVIBMODE];  // their quanta

    // translational energies the reacting disposal drew for three
    // products (reacting_disposal_exact): the relative energy of the
    // first two and the third's energy relative to their center of mass;
    // SCATTER_ThreeBodyScattering() applies them and clears the flag
    int three_flag;
    double three_eab,three_e3;
  };

  struct Params {             // VSS model parameters
    double diam;
    double omega;
    double tref;
    double alpha;
    double rotc1;
    double rotc2;
    double rotc3;
    double vibc1;
    double vibc2;
    double mr;
  };

 protected:
  int relaxflag,eng_exchange;
  double vr_indice;
  double **prefactor; // static portion of collision attempt frequency

  struct State precoln;       // state before collision
  struct State postcoln;      // state after collision

  Params **params;             // VSS params for each species
  int nparams;                // # of per-species params read in

  double ***elec_wt;          // precomputed electronic selection weights
                              //   elec_wt[isp][jsp][state] = degen * phi,
                              //   NULL row for species w/o electronic data
  int elec_wt_nsp;            // nspecies the tables were built for

  void SCATTER_TwoBodyScattering(Particle::OnePart *,
                                 Particle::OnePart *);
  void EEXCHANGE_NonReactingEDisposal(Particle::OnePart *,
                                      Particle::OnePart *);
  void SCATTER_ThreeBodyScattering(Particle::OnePart *,
                                   Particle::OnePart *,
                                   Particle::OnePart *);
  void EEXCHANGE_ReactingEDisposal(Particle::OnePart *,
                                   Particle::OnePart *,
                                   Particle::OnePart *);

  double sample_bl(RanKnuth *, double, double);
  double sample_rot_discrete(RanKnuth *, int, double, double);
  double rotrel (int, double);
  double vibrel (int, double);
  double reacting_pool_temp(double, int, double *, int, int *, double);
  void reacting_disposal_exact(Particle::OnePart **, int, double);
  double disposal_draw(Particle::OnePart **, int, double, double, int);

  void relax_electronic_mode(Particle::OnePart *, Particle::OnePart *,
                             double&, double, bool);
  void zero_elec(Particle::OnePart *);
  int has_custom(Particle::OnePart *);
  int elec_exchange(Particle::OnePart *, Particle::OnePart *);
  double get_elec_phi(int, int, int, double);
  void build_elec_wt();
  void free_elec_wt();
  int select_elec_state(Particle::OnePart *, Particle::OnePart *,
                        double, double, bool, bool);

  void read_param_file(char *);
  int wordparse(int, char *, char **);
};

}

#endif
#endif

/* ERROR/WARNING messages:

E: Illegal ... command

Self-explanatory.  Check the input script syntax and compare to the
documentation for the command.  You can use -echo screen as a
command-line option when running SPARTA to see the offending line.

E: Species %s did not appear in VSS parameter file

Self-explanatory.

E: VSS parameters do not match current species

Species cannot be added after VSS colision file is read.

E: Cannot open VSS parameter file %s

Self-explanatory.

E: Incorrect line format in VSS parameter file

Number of parameters in a line read from file is not valid.

E: Request for unknown parameter from collide

VSS model does not have the parameter being requested.

*/
