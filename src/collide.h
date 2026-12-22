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

#ifndef SPARTA_COLLIDE_H
#define SPARTA_COLLIDE_H

#include "pointers.h"
#include "memory.h"
#include "particle.h"

namespace SPARTA_NS {

#define DELTAPART 128

class Collide : protected Pointers {
 public:
  char *style;
  int rotstyle;       // none/smooth rotational modes
  int vibstyle;       // none/discrete/smooth vibrational modes
  int nearcp;         // 1 for near neighbor collisions
  int nearlimit;      // limit on neighbor serach for near neigh collisions
  int mcflag;         // 0 for NTC attempt counts (default)
                      // 1 for majorant collision frequency (MCF) attempt counts

  bigint ncollide_one,nattempt_one,nreact_one;
  bigint ncollide_running,nattempt_running,nreact_running;

  Collide(class SPARTA *, int, char **);
  virtual ~Collide();
  virtual void init();
  virtual void setup();
  virtual void collisions();

  virtual double vremax_init(int, int) = 0;
  virtual double attempt_collision(int, int, double) = 0;
  virtual double attempt_collision(int, int, int, double) = 0;
  virtual int test_collision(int, int, int,
                             Particle::OnePart *, Particle::OnePart *) = 0;
  virtual void setup_collision(Particle::OnePart *, Particle::OnePart *) = 0;
  virtual int perform_collision(Particle::OnePart *&, Particle::OnePart *&,
                                Particle::OnePart *&) = 0;
  virtual double extract(int, int, const char *) {return 0.0;}

  void modify_params(int, char **);
  void reset_vremax();

  virtual int pack_grid_one(int, char *, int);
  virtual int unpack_grid_one(int, char *);
  virtual void copy_grid_one(int, int);
  virtual void reset_grid_count(int);
  virtual void add_grid_one();
  virtual void adapt_grid();

  int ngroups;        // # of groups

 protected:
  int npmax;          // max # of particles in plist
  int *plist;         // list of particle indices for the entire cell

  int subcellflag;    // 1 if transient subcell method is enabled

  // transient subcell method data structs, used per grid cell
  // per-particle vectors are indexed same as plist
  // per-subcell vectors are indexed by flattened subcell ID
  // # of subcells <= # of particles in cell,
  //   so all vectors can be allocated to length npmax

  int *subcell_id;      // subcell ID of each particle in plist
  int *subcell_count;   // # of particles in each subcell
  int *subcell_first;   // plist index of 1st particle in each subcell
  int *subcell_next;    // plist index of next particle in same subcell
                        //   chain length = subcell_count of the subcell
  int *subcell_ring;    // list of subcell IDs in shell around a subcell

  int nglocal;        // current size of per-cell arrays
  int nglocalmax;     // max allocated size of per-cell arrays (vremax, remain)

  int *ngroup;        // # of particles in each group
  int *maxgroup;      // max # of particles allocated per group
  int **glist;        // indices into plist of particles in each group
  int **p2g;          // for each plist entry: 0 = igroup, 1 = index within glist

  int npair;          // # of group pairs to do collisions for
  int **gpair;        // Npairx3 list of group pairs to do collisions for
                      // 0 = igroup, 1 = jgroup, 2 = # of attempt collisions

  int max_nn;             // allocated size of nn_last_partner
  int *nn_last_partner;   // plist index+1 of last collision partner for each particle
                          // 0 = no collision yet (on this step)
  int max_nn_group;              // allocated size of nn_last_partner_igroup/jgroup
  int *nn_last_partner_igroup;   // ditto for two groups of particles
  int *nn_last_partner_jgroup;

  int ndelete,maxdelete;      // # of particles removed by chemistry
  int *dellist;               // list of particle indices to delete

  char *mixID;               // ID of mixture to use for groups
  class Mixture *mixture;    // ptr to mixture
  class RanKnuth *random;     // RNG for collision generation

  int vre_first;      // 1 for first run after collision style is defined
                      //   or after the species to group assignment changed
  int *species2group_last;  // mixture->species2group at the previous init()
  int nspecies_last;        // length of species2group_last
  int vre_start;      // 1 if reset vre params at start of each run
  int vre_every;      // reset vre params every this many steps
  bigint vre_next;    // next timestep to reset vre params on
  int remainflag;     // 1 if remain defined, else use random fraction
  int remainflag_last;  // remainflag setting during previous init()

  double ***vremax;   // max relative velocity, per cell, per group pair
  double ***remain;   // collision number remainder, per cell, per group pair
  double **vremax_initial;   // initial vremax value, per group pair

  int ngas_tally;            // copy of gas/gas Compute info setup by Update
  class Compute **glist_active;

  // recombination reactions

  int recombflag;               // 1 if recomb reactions enabled, 0 if not
  double recomb_boost_inverse;  // recombination rate boost factor from React
  int **recomb_ijflag;          // 1 if species I,J have recomb reaction(s)

  // discrete vibrational energy data structs

  int index_vibmode;   // index to custom vibmode vector

  // ambipolar approximation data structs

  int ambiflag;       // 1 if ambipolar option is enabled
  int ambispecies;    // species for ambipolar electrons
  int *ions;          // 1 if a species is an ambipolar ion, from fix ambipolar
  int index_ionambi;  // 2 custom ambipolar vectors
  int index_velambi;

  int maxelectron;              // max # elist can hold
  Particle::OnePart *elist;     // list of ambipolar electrons

  // an electron in elist has no row in the custom per-particle data
  // if a reaction turns it into a species with discrete vib modes,
  //   its mode levels are kept in elist_vibmode until it is added
  //   as a particle, elist_part = that electron during a collision

  Particle::OnePart *elist_part;
  int elist_vibmode[Particle::MAXVIBMODE];

  void mark_elist_part(Particle::OnePart *);
  void elist_to_particle(int);

  // vibmode levels of particle P, which may be elist_part

  inline int *vibmode_levels(Particle::OnePart *p)
  {
    if (p == elist_part) return elist_vibmode;
    return particle->eiarray[particle->ewhich[index_vibmode]]
      [p - particle->particles];
  }

  // for one grid cell or pair of groups in cell
  // Kokkos data

  int oldgroups;         // pass from parent to child class
  int copymode;          // 1 if copy of class (prevents deallocation of
                         //   base class when child copy is destroyed)
  int kokkos_flag;        // 1 if collide method supports Kokkos

  // inline functions
  // add particle N to Igroup and set its g2p entry in plist to K
  // delete Ith entry in Igroup and reset g2p entries as well

  inline void addgroup(int igroup, int pindex)
  {
    if (ngroup[igroup] == maxgroup[igroup]) {
      maxgroup[igroup] += DELTAPART;
      memory->grow(glist[igroup],maxgroup[igroup],"collide:grouplist");
    }
    int ng = ngroup[igroup];
    glist[igroup][ng] = pindex;
    p2g[pindex][0] = igroup;
    p2g[pindex][1] = ng;
    ngroup[igroup]++;
  }

  // set I in list A and J in list B as last partners of each other,
  //   clearing the entries of their previous partners that point back
  //   to them, so every nonzero entry is mutual, which nn_move() and
  //   the skip test in find_nn() and find_nn_group() rely on

  static void nn_pair(int *a, int *b, int i, int j)
  {
    int oi = a[i];
    if (oi && b[oi-1] == i+1) b[oi-1] = 0;
    int oj = b[j];
    if (oj && a[oj-1] == j+1) a[oj-1] = 0;
    a[i] = j+1;
    b[j] = i+1;
  }

  // near-neighbor last partner bookkeeping when slot TO of list A is
  //   vacated and the particle in slot FROM of A moves into it
  //   (FROM = TO if TO was the last slot)
  // a = last partner array of A, b = that of the list holding the
  //   partners, b = a for a single list
  // clear the partner's entry that points to the departed particle,
  //   move the moved particle's entry and repoint its partner's entry

  static void nn_move(int *a, int *b, int to, int from)
  {
    int p = a[to];
    if (p && b[p-1] == to+1) b[p-1] = 0;
    if (from == to) {
      a[to] = 0;
      return;
    }
    int m = a[from];
    if (a == b && m == to+1) m = 0;
    a[to] = m;
    if (m && b[m-1] == from+1) b[m-1] = to+1;
  }

  inline void delgroup(int igroup, int i)
  {
    int ng = ngroup[igroup];
    if (i < ng-1) {
      glist[igroup][i] = glist[igroup][ng-1];
      int pindex = glist[igroup][i];
      p2g[pindex][0] = igroup;
      p2g[pindex][1] = i;
    }
    ngroup[igroup]--;
  }

  template < int,int > void collisions_one();
  template < int,int > void collisions_one_subcell();
  template < int,int > void collisions_group();
  template < int > void collisions_one_ambipolar();
  template < int > void collisions_group_ambipolar();

  void subcell_alloc();
  void subcell_rebin(int, int, int, double *, double *);
  void subcell_bin_one(int, int, int, double *, double *);
  void subcell_unbin_one(int, int);

  void ambi_reset(int, int, int, Particle::OnePart *, Particle::OnePart *,
                  Particle::OnePart *, int *);
  void ambi_check();

  void grow_percell(int);
  int group_assignment_changed();

  int find_nn(int, int);
  int find_nn_group(int, int *, int, int *, int *, int *, int *);
  void realloc_nn(int, int *&);
  void set_nn(int);
  void set_nn_group(int);
};

}

#endif

/* ERROR/WARNING messages:

E: Collision mixture does not exist

Self-explanatory.

E: Collision mixture does not contain all species

The specified mixture must contain all species in the simulation so
that they can be assigned to collision groups.

E: Must use Kokkos-supported collision style if Kokkos is enabled

Self-explanatory.

E: Cannot (yet) use KOKKOS package with 'collide_modify vibrate discrete'

This feature is not yet supported.

E: Illegal ... command

Self-explanatory.  Check the input script syntax and compare to the
documentation for the command.  You can use -echo screen as a
command-line option when running SPARTA to see the offending line.

*/
