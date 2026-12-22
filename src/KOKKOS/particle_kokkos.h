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

#ifndef SPARTA_PARTICLE_KOKKOS_H
#define SPARTA_PARTICLE_KOKKOS_H

#include "stdio.h"
#include "particle.h"
#include "kokkos_type.h"
#include "cell_plist_kokkos.h"
#include "Kokkos_Random.hpp"
#include "rand_pool_wrap.h"

namespace SPARTA_NS {

struct TagParticleCompressReactions{};
struct TagCopyParticleReorderDestinations{};
struct TagFixedMemoryReorder{};
struct TagFixedMemoryReorderInit{};
struct TagSetIcellFromPlist{};
struct TagParticleReorder_COPYPARTICLELIST1{};
struct TagParticleReorder_COPYPARTICLELIST2{};
struct TagSetDPlistNewStyle{};

template<int NEED_ATOMICS, int REORDER_FLAG>
struct TagParticleSort{};

template<int NEED_ATOMICS>
struct TagParticleCount{};
template<int REORDER_FLAG>
struct TagParticleFillFlat{};


// map entry used by post_weight(): source particle index, the new particle
//   id, and the weight ratio that decides clone/delete.  ratio rides along
//   in the same struct so only one array crosses the bus per timestep

struct PostWeightPair { int i; int id; double ratio; };

class ParticleKokkos : public Particle {
 public:
  typedef int value_type;

  // methods

  ParticleKokkos(class SPARTA *);
  ~ParticleKokkos() override;
  static KOKKOS_INLINE_FUNCTION
  int add_particle_kokkos(t_particle_1d particles, int, int, int, int,
                           double *, double *, double, double);
#ifndef SPARTA_KOKKOS_EXACT
  void compress_migrate(int, int *) override;
#endif
  void sort_kokkos();
  void grow(int) override;
  void grow_species() override;
  void pre_weight() override;
  void post_weight() override;
  void update_class_variables();

  int add_custom(char *, int, int) override;
  void grow_custom(int, int, int) override;
  void remove_custom(int) override;
  void zero_custom(int) override;
  bigint memory_usage() override;
  void copy_custom(int, int) override;
  void pack_custom(int, char *) override;
  void unpack_custom(char *, int) override;

  KOKKOS_INLINE_FUNCTION
  void copy_custom_kokkos(int, int) const;

  // zero the custom attributes of particles LO through HI-1
  // Particle::add_particle() calls zero_custom() for every particle it
  //   creates, so a device path which adds particles must do the same or
  //   the new particle inherits whatever the slot last held
  // the no-arg version zeroes the unused slots NLOCAL to MAXLOCAL-1 and is
  //   for kernels which create a particle and then set its custom attributes
  //   before the kernel ends, see comment in the .cpp file

  void zero_custom_kokkos(int, int);
  void zero_custom_kokkos();
  void zero_custom_kokkos(const DeviceType &, int, int);
  void zero_custom_kokkos(const DeviceType &);

  // snapshot of the custom attributes of the first N particles, for the
  //   rollback of an UpdateKokkos::move() attempt (react/retry); the
  //   buffers are kept for further attempts until free_custom_backup()

  void backup_custom_kokkos(int);
  void restore_custom_kokkos();
  void free_custom_backup();

#ifndef SPARTA_KOKKOS_EXACT
  // pool for post_weight_device().  only the EXACT path needs to match the
  //   host RNG stream, so this exists only off EXACT.  unlike every other
  //   Kokkos class it cannot be seeded in the ctor initializer list -- see
  //   ParticleKokkos::ParticleKokkos() -- so it is seeded on first use
  Kokkos::Random_XorShift64_Pool<DeviceType> weight_rand_pool;
  int weight_rand_pool_seeded;
  void post_weight_device();

  typedef typename Kokkos::Random_XorShift64_Pool<DeviceType>::generator_type rand_type;

  //typedef typename Kokkos::Random_XorShift1024_Pool<DeviceType>::generator_type rand_type;
#else
  typedef RandWrap rand_type;
#endif

  KOKKOS_INLINE_FUNCTION
  double erot(int, double, rand_type &) const;

  KOKKOS_INLINE_FUNCTION
  double evib(int, double, rand_type &) const;

  KOKKOS_INLINE_FUNCTION
  void pack_custom_kokkos(int, char *) const;

  KOKKOS_INLINE_FUNCTION
  void unpack_custom_kokkos(char *, int) const;

  void wrap_kokkos();
  void update_species2group();
  void sync(ExecutionSpace, unsigned int);
  void sync_device_async(const DeviceType &, unsigned int);
  template<class... Exec>
  void sync_device_views(unsigned int, const Exec &...);
  void modify(ExecutionSpace, unsigned int);

  KOKKOS_INLINE_FUNCTION
  void operator()(TagParticleCompressReactions, const int&) const;

  template<int NEED_ATOMICS, int REORDER_FLAG>
  KOKKOS_INLINE_FUNCTION
  void operator()(TagParticleSort<NEED_ATOMICS,REORDER_FLAG>, const int&) const;

  template<int NEED_ATOMICS>
  KOKKOS_INLINE_FUNCTION
  void operator()(TagParticleCount<NEED_ATOMICS>, const int&) const;

  template<int REORDER_FLAG>
  KOKKOS_INLINE_FUNCTION
  void operator()(TagParticleFillFlat<REORDER_FLAG>, const int&) const;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagParticleReorder_COPYPARTICLELIST1, const int, int&, const bool&) const;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagParticleReorder_COPYPARTICLELIST2, const int) const;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagCopyParticleReorderDestinations, const int, int&, const bool&) const;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagFixedMemoryReorder, const int&) const;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagFixedMemoryReorderInit, const int&) const;

  KOKKOS_INLINE_FUNCTION
  void operator()(TagSetIcellFromPlist, const int&) const;


  tdual_particle_1d k_particles;
  tdual_species_1d k_species;
  DAT::tdual_int_2d k_species2group;

  DAT::tdual_int_1d k_ewhich,k_eicol,k_edcol;

  tdual_struct_tdual_int_1d_1d k_eivec;
  tdual_struct_tdual_float_1d_1d k_edvec;
  tdual_struct_tdual_int_2d_1d k_eiarray;
  tdual_struct_tdual_float_2d_1d k_edarray;

  int sorted_kk;

  inline
  int get_maxcellcount() {
    return maxcellcount;
  }

  inline
  void set_maxcellcount(int in) {
    maxcellcount = in;
  }

 private:
  struct CustomBackup *custom_backup;   // owned by the live object only

  t_particle_1d d_particles;
  t_species_1d d_species;

  t_particle_1d d_sorted;
  DAT::t_int_1d d_sorted_id;
  DAT::t_int_1d d_offsets_part;
  DAT::t_int_1d d_slot;         // flat sort: index of each particle in its cell
  DAT::t_int_1d d_pcell;        // flat sort: cell of each particle, contiguous
  int nParticlesWksp;
  DAT::tdual_int_scalar k_reorder_pass;
  DAT::t_int_scalar d_reorder_pass;
  HAT::t_int_scalar h_reorder_pass;

  int nbytes;
  int maxcellcount,ngrid;
  int collide_rot,vibstyle;
  double boltz;

  CellPList d_plist;
  DAT::t_int_1d d_cellcount;

  DAT::t_int_2d_lr d_lists;
  DAT::t_int_1d d_mlist;
  DAT::t_int_1d d_slist;

  HAT::t_int_2d_lr h_lists;
  HAT::t_int_1d h_mlist;
  HAT::t_int_1d h_slist;

  DAT::t_int_scalar d_resize;
  HAT::t_int_scalar h_resize;

  // work memory for reduced memory reordering
  t_particle_1d d_pswap1;
  t_particle_1d d_pswap2;

  // persistent scratch for post_weight(); grown, never reallocated per step
  Kokkos::DualView<PostWeightPair*,SPADeviceType> k_map;
  t_particle_1d d_newparticles;
};

KOKKOS_INLINE_FUNCTION
int ParticleKokkos::add_particle_kokkos(t_particle_1d particles, int index, int id,
      int ispecies, int icell, double *x, double *v, double erot, double evib)
{
  OnePart tmp;
  tmp.id = id;
  tmp.ispecies = ispecies;
  tmp.icell = icell;
  tmp.x[0] = x[0];
  tmp.x[1] = x[1];
  tmp.x[2] = x[2];
  tmp.v[0] = v[0];
  tmp.v[1] = v[1];
  tmp.v[2] = v[2];
  tmp.erot = erot;
  tmp.evib = evib;
  enum{PKEEP,PINSERT,PDONE,PDISCARD,PENTRY,PEXIT,PSURF};  // same as .cpp file
  tmp.flag = PKEEP;

  // base Particle::add_particle() relies on Particle::grow() zeroing
  //   new slots, so init the remaining members to the same values

  tmp.dtremain = 0.0;
  tmp.weight = 0.0;

  int realloc = 0;

  if (index < particles.extent(0)) {
    particles[index] = tmp;
  } else {
    realloc = 1;
  }

  return realloc;
}

/* ----------------------------------------------------------------------
   copy info for one particle in custom attribute vectors/arrays
   into location I from location J
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void ParticleKokkos::copy_custom_kokkos(int i, int j) const
{
  int m,ncol;

  // caller does not always check this
  // shouldn't be a problem, but valgrind can complain if memcpy to self
  // oddly memcpy(&particles[i],&particles[j],sizeof(OnePart)) seems OK

  if (i == j) return;

  // 4 flavors of vectors/arrays

  if (ncustom_ivec) {
    for (m = 0; m < ncustom_ivec; m++)
      k_eivec.view_device()[m].k_view.view_device()[i] = k_eivec.view_device()[m].k_view.view_device()[j];
  }
  if (ncustom_iarray) {
    for (m = 0; m < ncustom_iarray; m++)
      for (ncol = 0; ncol < k_eicol.view_device()[m]; ncol++)
        k_eiarray.view_device()[m].k_view.view_device()(i,ncol) = k_eiarray.view_device()[m].k_view.view_device()(j,ncol);
  }
  if (ncustom_dvec) {
    for (m = 0; m < ncustom_dvec; m++)
      k_edvec.view_device()[m].k_view.view_device()[i] = k_edvec.view_device()[m].k_view.view_device()[j];
  }
  if (ncustom_darray) {
    for (m = 0; m < ncustom_darray; m++)
      for (ncol = 0; ncol < k_edcol.view_device()[m]; ncol++)
        k_edarray.view_device()[m].k_view.view_device()(i,ncol) = k_edarray.view_device()[m].k_view.view_device()(j,ncol);
  }
}


/* ----------------------------------------------------------------------
   generate random rotational energy for a particle
   only a function of species index and species properties
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
double ParticleKokkos::erot(int isp, double temp_thermal, rand_type &erandom) const
{
 double eng,a,erm,b;

 if (!collide_rot) return 0.0;
 if (d_species[isp].rotdof < 2) return 0.0;

 if (d_species[isp].rotdof == 2)
   eng = -log(drand_open(erandom)) * boltz * temp_thermal;
 else {
   a = 0.5*d_species[isp].rotdof-1.0;
   // candidate range must cover the tail of x^a*exp(-x) (mode a, mean a+1,
   // std dev sqrt(a+1)); scale the cut-off with dof rather than fixing it
   // at 10 kT, which is below the mean for large dof
   double xmax = a + 1.0 + 9.0*sqrt(a+1.0);
   while (1) {
     erm = xmax*erandom.drand();
     b = pow(erm/a,a) * exp(a-erm);
     if (b > erandom.drand()) break;
   }
   eng = erm * boltz * temp_thermal;
 }

 return eng;
}

/* ----------------------------------------------------------------------
   generate random vibrational energy for a particle
   only a function of species index and species properties
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
double ParticleKokkos::evib(int isp, double temp_thermal, rand_type &erandom) const
{
  double eng,a,erm,b;

  enum{NONE,DISCRETE,SMOOTH};            // several files
  if (vibstyle == NONE || d_species[isp].vibdof < 2) return 0.0;

  eng = 0.0;
  if (vibstyle == DISCRETE && d_species[isp].vibdof == 2) {
    int ivib = static_cast<int> (-log(drand_open(erandom)) * temp_thermal /
                                 d_species[isp].vibtemp[0]);
    eng = ivib * boltz * d_species[isp].vibtemp[0];
  } else if (vibstyle == SMOOTH || d_species[isp].vibdof >= 2) {
    if (d_species[isp].vibdof == 2)
      eng = -log(drand_open(erandom)) * boltz * temp_thermal;
    else if (d_species[isp].vibdof > 2) {
      a = 0.5*d_species[isp].vibdof-1.;
      // candidate range must cover the tail of x^a*exp(-x) (mode a, mean a+1,
      // std dev sqrt(a+1)); scale the cut-off with dof rather than fixing it
      // at 10 kT, which is below the mean for large dof
      double xmax = a + 1.0 + 9.0*sqrt(a+1.0);
      while (1) {
        erm = xmax*erandom.drand();
        b = pow(erm/a,a) * exp(a-erm);
        if (b > erandom.drand()) break;
      }
      eng = erm * boltz * temp_thermal;
    }
  }

  return eng;
}

KOKKOS_INLINE_FUNCTION
void ParticleKokkos::pack_custom_kokkos(int n, char *buf) const
{
  int i,j;
  char *ptr = buf;

  if (ncustom_ivec) {
    for (i = 0; i < ncustom_ivec; i++) {
      memcpy(ptr,&(k_eivec.view_device()(i).k_view.view_device()(n)),sizeof(int));
      ptr += sizeof(int);
    }
  }
  if (ncustom_iarray) {
    for (i = 0; i < ncustom_iarray; i++) {
      const int ncols = k_eicol.view_device()[i];
      for (j = 0; j < ncols; j++) {
        memcpy(ptr,&(k_eiarray.view_device()(i).k_view.view_device()(n,j)),sizeof(int));
        ptr += sizeof(int);
      }
    }
  }

  ptr = ROUNDUP(ptr);

  if (ncustom_dvec) {
    for (i = 0; i < ncustom_dvec; i++) {
      memcpy(ptr,&(k_edvec.view_device()(i).k_view.view_device()(n)),sizeof(double));
      ptr += sizeof(double);
    }
  }
  if (ncustom_darray) {
    for (i = 0; i < ncustom_darray; i++) {
      const int ncols = k_edcol.view_device()[i];
      for (j = 0; j < ncols; j++) {
        memcpy(ptr,&(k_edarray.view_device()(i).k_view.view_device()(n,j)),sizeof(double));
        ptr += sizeof(double);
      }
    }
  }
}

KOKKOS_INLINE_FUNCTION
void ParticleKokkos::unpack_custom_kokkos(char *buf, int n) const
{
  int i,j;
  char *ptr = buf;

  if (ncustom_ivec) {
    for (i = 0; i < ncustom_ivec; i++) {
      memcpy(&(k_eivec.view_device()(i).k_view.view_device()(n)),ptr,sizeof(int));
      ptr += sizeof(int);
    }
  }
  if (ncustom_iarray) {
    for (i = 0; i < ncustom_iarray; i++) {
      const int ncols = k_eicol.view_device()[i];
      for (j = 0; j < ncols; j++) {
        memcpy(&(k_eiarray.view_device()(i).k_view.view_device()(n,j)),ptr,sizeof(int));
        ptr += sizeof(int);
      }
    }
  }

  ptr = ROUNDUP(ptr);

  if (ncustom_dvec) {
    for (i = 0; i < ncustom_dvec; i++) {
      memcpy(&(k_edvec.view_device()(i).k_view.view_device()(n)),ptr,sizeof(double));
      ptr += sizeof(double);
    }
  }
  if (ncustom_darray) {
    for (i = 0; i < ncustom_darray; i++) {
      const int ncols = k_edcol.view_device()[i];
      for (j = 0; j < ncols; j++) {
        memcpy(&(k_edarray.view_device()(i).k_view.view_device()(n,j)),ptr,sizeof(double));
        ptr += sizeof(double);
      }
    }
  }
}


}

#endif

/* ERROR/WARNING messages:

*/
