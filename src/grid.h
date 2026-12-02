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

#ifndef SPARTA_GRID_H
#define SPARTA_GRID_H

#include "stdio.h"
#include "pointers.h"
#include "hash3.h"
#include "my_page.h"
#include "surf.h"

namespace SPARTA_NS {

class Grid : protected Pointers {
 public:
  int exist;            // 1 if grid is defined
  int exist_ghost;      // 1 if ghost cells exist
  int changed;          // set by notify_changed() when grid/surf topology changes
                        // (e.g. ablation, adaptation); consumed by KOKKOS to
                        // resync per-cell surf graphs to device mid-run
  int clumped;          // 1 if grid ownership is clumped, due to RCB
                        // if not, some operations are not allowed

  bigint ncell;         // global count of child cells (unsplit+split, no sub)
  bigint nunsplit;      // global count of unsplit cells
  bigint nsplit;        // global count of split cells
  bigint nsub;          // global count of split sub cells

  int maxlevel;         // max level of any child cell in grid, 0 = root
  int plevel_limit;     // allocation bound of plevels

  int uniform;          // 1 if all child cells are at same level, else 0
  int unx,uny,unz;      // if uniform, effective global Nx,Ny,Nz of finest grid
  double cutoff;        // cutoff for ghost cells, -1.0 = infinite
  double cell_epsilon;  // half of smallest cellside of any cell in any dim
  int cellweightflag;   // 0/1+ for no/yes usage of cellwise fnum weighting

  int surfgrid_algorithm;  // algorithm for overlap of surfs & grid cells
  int maxsurfpercell;   // max surf elements in one child cell
  int maxsplitpercell;  // max split cells in one child cell

  int ngroup;           // # of defined groups
  char **gnames;        // name of each group
  int *bitmask;         // one-bit mask for each group
  int *inversemask;     // inverse mask for each group

  double tmap,tsplit;   // timing breakdowns of both grid2surf() algs
  double tcomm1,tcomm2,tcomm3,tcomm4;

  int copy,copymode; // used by Kokkos, prevent deallocation of
                     //  base class when child copy is destroyed

  // custom vectors/arrays for per-grid data
  // ncustom > 0 if there is any custom per-grid datta
  // these variables are public, others below are private

  int ncustom;              // # of custom grid attributes, some may be deleted
  char **ename;             // name of each attribute
  int *etype;               // type = INT/DOUBLE of each attribute
  int *esize;               // size = 0 for vector, N for array columns
  int *estatus;             // status = 0/1 for each attribute
                            //   0 = only owned values are stored
                            //   1 = owned + ghost values are stored
                            // NOTE: unlike Surf::estatus, this flag is written
                            //   but never read, and there is no Grid analog of
                            //   Surf::spread_custom() to refresh ghost values.
                            //   Ghost custom values are only made valid by
                            //   acquire_ghosts(), which packs them via
                            //   pack_custom().  So after a "custom grid set"
                            //   between runs, ghost values are stale until the
                            //   next ghost acquisition.  Any consumer that
                            //   needs custom values on ghost cells must not
                            //   assume estatus == 1 means they are current.
  int *ewhich;              // index into eivec,eiarray,edvec,edarray for data

  int **eivec;              // pointer to each integer vector
  int ***eiarray;           // pointer to each integer array
  double **edvec;           // pointer to each double vector
  double ***edarray;        // pointer to each double array

  // cell ID hash (owned + ghost, no sub-cells)

#ifdef SPARTA_MAP
  typedef std::map<cellint,int> MyHash;
#elif SPARTA_UNORDERED_MAP
  typedef std::unordered_map<cellint,int> MyHash;
#else
  typedef std::tr1::unordered_map<cellint,int> MyHash;
#endif

  MyHash *hash;
  int hashfilled;             // 1 if hash is filled with cell IDs
  int hashcurrent;            // 1 if every owned+ghost child cell ID in the
                              //   hash maps to its CURRENT local index, so a
                              //   full rehash() can be skipped.  set by
                              //   rehash(), kept true by the incremental
                              //   patches in remove_marked_cells(), and
                              //   cleared by any other operation which moves
                              //   cells (migrate, rebalance, adapt, ...)

  // dense alternative to hash for the uniform-grid fast path in Update::move()
  //   maps a cell's position within this proc's halo straight to its local
  //   index, so a lookup is one indexed load rather than a chain of probes
  // sized by the halo, not the global grid, so it is O(nlocal+nghost) per proc
  //   and constant under weak scaling
  // halo_[ijk]lo is the ring position where the halo arc begins, so a
  //   periodically wrapped ghost layer needs no special case
  // NULL means unavailable -- optmove not requested, a non-uniform grid, or a
  //   halo whose bounding box holds far more sites than it has cells -- and
  //   callers must fall back to hash

  int *halo_index;            // -1 where this proc holds no cell
  int maxhalo;                // allocated length of halo_index
  int halo_ilo,halo_jlo,halo_klo;
  int halo_nx,halo_ny,halo_nz;

  // list data structs

  MyPage<surfint> *csurfs;    // lists of surf indices for
                              // owned + ghost child cells with surfs
  MyPage<int> *csplits;       // lists of sub cell offsets for
                              // owned + ghost split info
  MyPage<int> *csubs;         // lists of sub cell indices for
                              // owned + ghost split info
  MyPage<surfint> *ccollpage; // per-step collision lists, see ChildCell
  int ccollmax;               // longest list ccollpage can hold
  int *collcells;             // cells with a collision list set this step
  int ncollcells,maxcollcells;
  bigint surflist_churn;      // bytes of cut lists and piece maps replaced
                              //   since the last compact_surf_lists()

  // bin index over owned+ghost child cells for box -> candidate-cell
  //   queries, see cells_in_box()
  // built lazily on first query, cleared whenever cells move

  int cellbinvalid;
  int cellbingen;             // # of rebuilds, for a device mirror
  int cellnbin[3];
  double cellbinlo[3],cellbininv[3];
  int *cellbinstart;          // CSR offsets per bin
  int *cellbinlist;           // cell indices, binned by cell bbox
  int ncellbin;               // # of cells when the bins were built
  int *cellstamp;             // dedup stamp per cell
  int cellstampcur;
  int *cellcand;              // query result buffer
  int maxcellcand;

  // owned or ghost child cell
  // includes unsplit cells, split cells, sub cells in any order
  // ghost cells are appended to owned

  struct SPARTA_ALIGN(64) ChildCell {
    cellint id;               // ID of child cell
    int level;                // level of cell in hierarchical grid, 0 = root
    int proc;                 // proc that owns this cell
    int ilocal;               // index of this cell on owning proc
                              // must be correct for all ghost cells

    cellint neigh[6];         // info on 6 neighbor cells that fully overlap faces
                              // order = XLO,XHI,YLO,YHI,ZLO,ZHI
                              // nmask has flags for what the values represent
                              // for nmask 0,3: index into cells (own or ghost)
                              // for nmask 1,4: index into pcells
                              // for nmask 2,5: neigh is unknown, value ignored
                              // if unknown or non-PBC boundary or 2d ZLO/ZHI, ignored
                              // must be cellint, b/c sometimes stores cell IDs

    int nmask;                // 3 bits for each of 6 values in neigh
                              // 0 = index of child neighbor I own
                              // 1 = index of parent neighbor in pcells
                              // 2 = unknown child neighbor
                              // 3 = index of PBC child neighbor I own
                              // 4 = index of PBC parent neighbor in pcells
                              // 5 = unknown PBC child neighbor
                              // 6 = non-PBC boundary or ZLO/ZHI in 2d

    double lo[3],hi[3];       // opposite corner pts of cell

    int nsurf;                // # of surf elements in cell
                              // -1 = empty ghost cell
    surfint *csurfs;          // indices of surf elements in cell
                              // sometimes global surf IDs are stored
                              // for sub cells, lo/hi/nsurf/csurfs
                              //   are same as in split cell containing them
    int ncoll;                // # of surfs the mover tests particles in
    surfint *ccoll;           //   this cell against, and their indices
                              // ccoll = NULL: the cut list nsurf/csurfs
                              // else a list set for one step by a fix
                              //   which moves surfs, see set_collision_surfs()

    int nsplit;               // 1, unsplit cell
                              // N > 1, split cell with N sub cells
                              // N <= 0, neg of sub cell index (0 to Nsplit-1)
    int isplit;               // index into sinfo
                              // set for split and sub cells, -1 if unsplit
  };

  // info specific to owned child cell
  // includes unsplit cells, split cells, sub cells in same order as cells

  struct ChildInfo {
    int count;                // # of particles in this cell, 0 if split cell
    int first;                // index of 1st particle in this cell, -1 if none

    int mask;                 // grid group mask
    int type;                 // OUTSIDE,INSIDE,OVERLAP,UNKNOWN
    int corner[8];            // corner flags, 4/8 in 2d/3d
                              // OUTSIDE,INSIDE,UNKNOWN
                              // ordered x first, y next, z last
                              // for sub cells, type/corner
                              //   are same as in split cell containing them

    double volume;            // flow volume of cell or sub cell
                              // entire cell volume for split cell
    double weight;            // fnum weighting for this cell
  };

  // additional info for owned or ghost split cell or sub cell
  // ghost split cell info is appended to owned split cell info

  struct SplitInfo {
    int icell;                // index of split cell this sub cell belongs to
    int xsub;                 // which sub cell (0 to Nsplit-1) xsplit is in
    double xsplit[3];         // coords of point in split cell
    int *csplits;             // sub cell (0 to Nsplit-1) each Nsurf belongs to
    int *csubs;               // indices in cells of Nsplit sub cells
  };

  // one owned cell whose number of flow pieces changes, applied in
  //   place by restructure_split_cells()

  struct SplitChange {
    int icell;                // owned split or unsplit cell
    int nsplitnew;            // its new # of pieces, 1 = becomes unsplit
    int nsurf;                // # of surfs in the cell, = length of map
    int *map;                 // piece each surf of the cut list belongs to
    int xsub;                 // reference piece and point for split2d/3d
    double xsplit[3];
    double *vols;             // flow volume of each piece
  };

  struct ParentLevel {
    int nbits;                // nbits = # of bits to store parent ID at this level
    int newbits;              // newbits = extra bits to store children of this parent
    int nx,ny,nz;             // child grid below this parent level
    bigint nxyz;              // # of child cells of this parent level
  };

  struct ParentCell {
    cellint id;               // ID of parent cell
    double lo[3],hi[3];       // opposite corner pts of cell
  };

  int nlocal;                 // # of child cells I own (all 3 kinds)
  int nghost;                 // # of ghost child cells I store (all 3 kinds)
  int nempty;                 // # of empty ghost cells I store
  int nunsplitlocal;          // # of unsplit cells I own
  int nunsplitghost;          // # of ghost unsplit cells I store
  int nsplitlocal;            // # of split cells I own
  int nsplitghost;            // # of ghost split cells I store
  int nsublocal;              // # of sub cells I own
  int nsubghost;              // # of ghost sub cells I store
  int nparent;                // # of parent cell neighbors I store

  int maxlocal;               // size of cinfo
  int maxparent;              // size of pcells

  // subroute = 1 if a particle migrating into a ghost sub cell is routed
  //   to the owner's split cell, which resolves the sub cell itself,
  //   rather than to the owner's copy of the sub cell: a fix which
  //   restructures split cells in place moves sub cells without
  //   informing the ghost copies (see restructure_split_cells())

  int subroute;

  // cells moved by the last restructure_split_cells(), old -> new index,
  //   for a caller which labels particles by cell outside Grid

  int nmoved,maxmoved;
  int *movedfrom,*movedto;

  // change journal, kept when journalflag is set (GridKokkos): what the
  //   primitives which change cells during a run touched since the
  //   journal was last cleared, so a device mirror of the grid can be
  //   patched rather than re-uploaded
  //   dirtycell = cells whose ChildCell/ChildInfo changed (may repeat)
  //   dirtysinfo = split info entries which changed
  //   cutrec/cutbuf = cut lists replaced, one record per cell: the list
  //     is copied at cutbuf[offset], n long, as local surf indices
  //   collrec/collbuf = collision lists set since the last reset
  //   both record lists are keyed by the cell index at the time of the
  //     call; the moves of a restructure are applied to them

  struct ListRecord {
    int icell;
    int n;
    bigint offset;
  };

  int journalflag;
  int ndirtycell,maxdirtycell;
  int *dirtycell;
  int ndirtysinfo,maxdirtysinfo;
  int *dirtysinfo;
  int ncutrec,maxcutrec;
  ListRecord *cutrec;
  int *cutbuf;
  bigint ncutbuf,maxcutbuf;
  int ncollrec,maxcollrec;
  ListRecord *collrec;
  int *collbuf;
  bigint ncollbuf,maxcollbuf;
  int collreset;              // 1 if reset_collision_surfs() was called
  int nbinpatch,maxbinpatch;  // cells replaced in the bin index, old
  int *binpatchfrom,*binpatchto;   //   and new index

  void journal_cell(int);
  void journal_sinfo(int);
  void journal_list(int, int, surfint *, int);
  void journal_clear();

  ChildCell *cells;           // list of owned and ghost child cells
  ChildInfo *cinfo;           // extra info for nlocal owned cells
  SplitInfo *sinfo;           // extra info for owned and ghost split cells

  ParentLevel *plevels;       // list of parent levels, level = root = simulation box
  ParentCell *pcells;         // list of parent cell neighbors

  // restart buffers, filled by read_restart

  int nlocal_restart;
  cellint *id_restart;
  int *level_restart,*nsplit_restart;
  int *mask_restart;
  char *cvalues_restart;

  // methods

  Grid(class SPARTA *);
  ~Grid();
  void remove();
  void init();
  void add_child_cell(cellint, int, double *, double *);
  void add_split_cell(int);
  void add_sub_cell(int, int);
  void split_cell_set(int, int, int *, int *, int, double *, double *);
  void split_cell_unset(int);
  int remove_marked_cells();
  int restructure_check(int, SplitChange *);
  void restructure_split_cells(int, SplitChange *);
  void move_cell(int, int);
  void relink_sub_cells(int, int, int, int);
  void move_sinfo(int, int);
  void route_ghost_subcells();
  int neighscan;              // 1 if move_cell() could not repair a link
  void notify_changed();
  int set_minlevel();
  void set_maxlevel();
  void setup_owned();
  void remove_ghosts();
  void acquire_ghosts(int surfflag=1);
  void rehash();
  void update_halo_index();
  void halo_free(int *);
  void find_neighbors();
  void unset_neighbors();
  void reset_neighbors();
  void set_inout();
  void check_uniform();
  void type_check(int flag=1);
  void weight(int, char **);
  void weight_one(int);

  void refine_cell(int, int *, class Cut2d *, class Cut3d *);
  void coarsen_cell(cellint, int, double *, double *,
                    int, int *, int *, int *, void **, char **,
                    class Cut2d *, class Cut3d *);

  void group(int, char **);
  int add_group(const char *);
  int find_group(const char *);
  int check_uniform_group(int, int *, double *, double *);

  void write_restart(FILE *);
  void read_restart(FILE *);
  bigint size_restart();
  bigint size_restart(int);
  bigint pack_restart(char *);
  bigint unpack_restart(char *);

  virtual bigint memory_usage();

  void debug();

  // grid_collate.cpp
  // including callback function and callback data

  void collate_vector_implicit(int, cellint *, double *, double *);
  void collate_array_implicit(int, int, cellint *, double **, double **);
  void owned_to_ghost_array(int, int, cellint *, double **, double **);

  static int rendezvous_owned_to_ghost(int, char *, int &, int *&,
                                       char *&, void *);
  int ncol_rvous;
  double **owned_data_rvous;

  // grid_comm.cpp

  bigint pack_one(int, char *, int, int, int, int);
  bigint unpack_one(char *, int, int, int, int sortflag=0);
  bigint pack_one_adapt(char *, char *, int);
  bigint pack_particles(int, char *, int);
  bigint unpack_particles(char *, int, int);
  void unpack_particles_adapt(int, char *);
  void compress();

  // grid_custom.cpp

  int find_custom(char *);
  virtual int add_custom(char *, int, int);
  virtual void allocate_custom(int);
  virtual void reallocate_custom(int, int);
  virtual void remove_custom(int);
  virtual void copy_custom(int, int);

  void write_restart_custom(FILE *);
  void read_restart_custom(FILE *);
  int sizeof_custom();
  virtual int pack_custom(int, char *, int);
  virtual int unpack_custom(char *, int);

  // grid_surf.cpp

  void surf2grid(int, int outflag=1);
  void surf2grid_implicit(int, int outflag=1);
  void surf2grid_one(int, int, int, int, class Cut3d *, class Cut2d *);
  double cell_volume(double *, double *);
  void add_cut3d_counts(bigint, bigint);
  int surfs_in_cell(int, int, surfint *, surfint *, int);
  int cut_cell(int, double *&, int *, int *, int &, double *);
  void set_cell_surfs(int, int, surfint *);
  void set_cell_type(int, int);
  void set_cell_overlap(int, double, int *);
  void set_split_info(int, int *, int, double *, double *);
  void compact_surf_lists();
  void add_sub_cell_at(int, int, int);
  int halo_site(int);
  void rebin_cell(int, int);
  void collision_page(int);
  void set_collision_surfs(int, int, surfint *);
  void reset_collision_surfs();
  int cells_in_box(double *, double *, int **);
  void build_cell_bins();
  void clear_cell_bins();
  void reindex_ghost_surfs(int, int *);
  void clear_surf();
  void clear_surf_implicit();
  void clear_surf_restart();
  void combine_split_cell_particles(int, int);
  void assign_split_cell_particles(int);
  int point_outside_surfs(int, double *);
  int outside_surfs(int, double *, double *);
  void allocate_surf_arrays();
  int *csubs_request(int);

  // grid_id.cpp

  void id_point_child(double *, double *, double *, int, int, int,
                      int &, int &, int &);
  cellint id_parent_of_child(cellint, int);
  int id_find_child(cellint, int, double *, double *, double *);
  cellint id_uniform_level(int, int, int, int);
  void id_find_child_uniform_level(int, int, double *, double *, double *,
                                   int &, int &, int &);
  cellint id_neigh_same_parent(cellint, int, int);
  cellint id_neigh_same_level(cellint, int, int);
  cellint id_refine(cellint, int, int);
  cellint id_coarsen(cellint, int);
  cellint id_ichild(cellint, cellint, int);
  int id_level(cellint);
  void id_child_lohi(int, double *, double *, cellint, double *, double *);
  void id_lohi(cellint, int, double *, double *, double *, double *);
  int id_bits(int, int, int);
  void id_num2str(cellint, char *);

  // extract/return neighbor flag for iface from per-cell nmask
  // inlined for efficiency

  inline int neigh_decode(int nmask, int iface) {
    return (nmask & neighmask[iface]) >> neighshift[iface];
  }

  // overwrite neighbor flag for iface in per-cell nmask
  // first line zeroes the iface bits via one's complement of mask
  // inlined for efficiency
  // return updated nmask

  inline int neigh_encode(int flag, int nmask, int iface) {
    nmask &= ~neighmask[iface];
    nmask |= flag << neighshift[iface];
    return nmask;
  }

 protected:
  void collate_implicit(int, int, cellint *, double **, double **);

  int me;
  int maxcell;             // size of cells
  int maxsplit;            // size of sinfo
  int maxbits;             // max bits allowed in a cell ID

  int neighmask[6];        // bit-masks for each face in nmask
  int neighshift[6];       // bit-shifts for each face in nmask

  class Cut2d *cut2d;
  class Cut3d *cut3d;

  int unset_flag;          // flag for unset/reset neighbor methods

  // Particle class values used for packing/unpacking particles in grid comm

  int ncustom_particle;
  int nbytes_particle,nbytes_particle_custom,nbytes_particle_total;

  // custom vectors/arrays for per-grid data
  // these variables are private, others above are public

  int ncustom_ivec;         // # of integer vector attributes
  int ncustom_iarray;       // # of integer array attributes
  int *icustom_ivec;        // index into ncustom for each integer vector
  int *icustom_iarray;      // index into ncustom for each integer array
  int *eicol;               // # of columns in each integer array (esize)

  int ncustom_dvec;         // # of double vector attributes
  int ncustom_darray;       // # of double array attributes
  int *icustom_dvec;        // index into ncustom for each double vector
  int *icustom_darray;      // index into ncustom for each double array
  int *edcol;               // # of columns in each double array (esize)

  // connection between one of my cells and a neighbor cell on another proc

  struct Connect {
    int itype;           // type of sending cell
    int marktype;        // new type value (IN/OUT) for neighbor cell
    int jcell;           // index of neighbor cell on receiving proc (owner)
  };

  // bounding box for a clump of grid cells

  struct Box {
    double lo[3],hi[3];    // opposite corners of extended bbox
    int proc;              // proc that owns it
  };

  // tree of RCB cuts for a partitioned uniform block of grid cells

  struct GridTree {
    int dim,cut;
  };

  // data structs for rendezvous comm

  struct InRvous {
    int proc;
    surfint surfID;
  };

  struct OutRvousLine {
    Surf::Line line;
  };

  struct OutRvousTri {
    Surf::Tri tri;
  };

  // union data struct for packing 32-bit and 64-bit ints into double bufs
  // this avoids aliasing issues by having 3 pointers (double,int,uint)
  //   to same buf memory
  // constructor for 32-bit int or uint prevents compiler
  //   from possibly calling the double constructor when passed an int/uint
  // copy to a double *buf:
  //   buf[m++] = ubuf(foo).d, where foo is a 32-bit or 64-bit int or uint
  // copy from a double *buf:
  //   foo = (int) ubuf(buf[m++]).i or foo = (cellint) ubuf(buf[m++]).u
  //         where (int) or (surfint) or (cellint) matches foo
  //   the cast prevents compiler warnings about possible truncation

  union ubuf {
    double d;
    int64_t i;
    uint64_t u;
    ubuf(double arg) : d(arg) {}
    ubuf(int64_t arg) : i(arg) {}
    ubuf(int arg) : i(arg) {}
    ubuf(uint64_t arg) : u(arg) {}
    ubuf(uint32_t arg) : u(arg) {}
  };

  // surf ID hashes

#ifdef SPARTA_MAP
    typedef std::map<surfint,int> MySurfHash;
    typedef std::map<surfint,int>::iterator MyIterator;
#elif SPARTA_UNORDERED_MAP
    typedef std::unordered_map<surfint,int> MySurfHash;
    typedef std::unordered_map<surfint,int>::iterator MyIterator;
#else
    typedef std::tr1::unordered_map<surfint,int> MySurfHash;
    typedef std::tr1::unordered_map<surfint,int>::iterator MyIterator;
#endif

  // private methods

  void surf2grid_cell_algorithm(int);
  void surf2grid_surf_algorithm(int);
  void surf2grid_split(int, int);
  void recurse2d(cellint, int, double *, double *,
                 int, Surf::Line *, double *, double *,
                 int &, int &, int **&, MyHash *, MyHash *);
  void recurse3d(cellint, int, double *, double *,
                 int, Surf::Tri *, double *, double *,
                 int &, int &, int **&, MyHash *, MyHash *);
  void partition_grid(int, int, int, int, int, int, int, int, GridTree *);
  void mybox(int, int, int, int &, int &, int &, int &, int &, int &,
             GridTree *);
  void box_drop(int *, int *, int, int, GridTree *, int &, int *);

  void acquire_ghosts_all(int);
  void acquire_ghosts_near(int);
  void acquire_ghosts_near_less_memory(int);

  void box_intersect(double *, double *, double *, double *,
                     double *, double *);
  int box_overlap(double *, double *, double *, double *);
  int box_periodic(double *, double *, Box *);

  virtual void grow_cells(int, int);
  virtual void grow_pcells();
  virtual void grow_sinfo(int);

  int point_outside_surfs_implicit(int, double *);
  int point_outside_surfs_explicit(int, double *);
  void push_reference_outside_surfs(int, double *, double);

  void surf2grid_stats();
  void flow_stats();
  double flow_volume();

  // callback function for ring communication and class variable to access

  int unpack_ghosts_surfflag;
  static void unpack_ghosts(int, char *, void *);

  // callback functions for rendezvous communication

  static int rendezvous_surfrequest(int, char *, int &, int *&, char *&, void *);
};

}

#endif

/* ERROR/WARNING messages:

E: Cell ID has too many bits

Cell IDs must fit in 32 bits (SPARTA small integer) or 64 bits (SPARTA
big integer), as specified by the -DSPARTA_SMALL, -DSPARTA_BIG, or
-DSPARTA_BIGBIG options in the machine Makefile used to build
SPARTA.  See Section 2.2 of the manual for details.  And see Section
4.8 for details on how cell IDs are formatted.

E: Owned cells with unknown neighbors = %d

One or more grid cells have unknown neighbors which will prevent
particles from moving correctly.  Please report the issue to the
SPARTA developers.

E: Grid in/out self-mark error %d for icell %d, icorner %d, connect %d %d, other cell %d, other corner %d, values %d %d\n

A grid cell was incorrectly marked as inside, outside, or overlapping
with surface elements.  Please report the issue to the SPARTA
developers.

E: Grid in/out other-mark error %d\n

Grid cell marking as inside, outside, or overlapping with surface
elements failed.  Please report the issue to the SPARTA developers.

E: Cell type mis-match when marking on self

Grid cell marking as inside, outside, or overlapping with surface
elements failed.  Please report the issue to the SPARTA developers.

E: Parent cell child missing

Hierarchical grid traversal failed.  Please report the issue to the
SPARTA developers.

E: Cell type mis-match when marking on neigh proc

Grid cell marking as inside, outside, or overlapping with surface
elements failed.  Please report the issue to the SPARTA developers.

E: Grid cells marked as unknown = %d

Grid cell marking as inside, outside, or overlapping with surface
elements did not successfully mark all cells.  Please report the issue
to the SPARTA developers.

W: Grid cell interior corner points marked as unknown = %d

Corner points of grid cells interior to the simulation domain were not
all marked successfully as inside, outside, or overlapping with
surface elements.  This should normally not happen, but does
not affect simulations.

E: Grid cell corner points on boundary marked as unknown = %d

Corner points of grid cells on the boundary of the simulation domain
were not all marked successfully as inside, outside, or overlapping
with surface elements.  Please report the issue to the SPARTA
developers.

E: Cannot weight cells before grid is defined

Self-explanatory.

E: Illegal ... command

Self-explanatory.  Check the input script syntax and compare to the
documentation for the command.  You can use -echo screen as a
command-line option when running SPARTA to see the offending line.

E: Cannot use weight cell radius unless axisymmetric

An axisymmetric model is required for this style of cell weighting.

*/
