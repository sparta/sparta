/* -*- c++ -*- ----------------------------------------------------------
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

#ifndef SPARTA_GRID_MACRO_H
#define SPARTA_GRID_MACRO_H

#include "pointers.h"

namespace SPARTA_NS {

// macro grid = coarser output grid overlaid on the hierarchical grid
// each owned child cell (leaf) stores its macro level in a custom per-grid
//   integer vector, MACRO_NAME, 0 = unset = leaf is its own macro cell
// the macro cell of a leaf is its ancestor at the macro level, so macro
//   cells always tile the simulation box
// a macro cell with more than one leaf contains no cells with surfs
// per-grid values of computes and fix ave/grid that post-process their
//   tallies are evaluated on macro cells by summing the tallies of their leaves

#define MACRO_NAME "macro_level"

class MacroGrid : protected Pointers {
 public:
  enum{COMPUTE,FIX};

  // a per-grid quantity that can be evaluated on macro cells

  struct Value {
    char *id;                 // ID of compute or fix
    int which;                // COMPUTE or FIX
    int argindex;             // column of compute or fix, 0 for vector
    class Compute *compute;   // compute whose post_process_grid_rows() is used
    int index;                // value index passed to the compute
    double **tally;           // per-cell tallies of owned cells
    int *cols;                // columns of tally used by this value
    int ncol;                 // # of columns
    int nsample;              // # of samples summed in tally, 0 if none yet
    int *fresh;               // per-cell flag, 1 if tally has no samples yet
                              //   since the cell was created, NULL if none
    int groupbit;             // grid group of fix ave/grid, 0 if none
    int cgroupbit;            // grid group of the compute, 0 if all cells
  };

  // values evaluated on the rows by rows(), registered by dump grid
  //   and by grid-style variables evaluated on macro cells

  int nreg;                   // # of registered values
  Value *reg;                 // their definitions

  // macro cells this proc owns after rows()

  int nrow;                   // # of macro cells (rows)
  cellint *rid;               // ID of each
  int *rlevel;                // level
  int *rsplit;                // 0, or sub cell index + 1 for a sub cell
  double **rlo,**rhi;         // corner points
  double *rvol;               // flow volume
  int nrvalue;                // # of values per row in rvalue
  double **rvalue;            // nrow x nvalue values
  bigint ninvalid;            // # of macro cells which did not tile, global

  MacroGrid(class SPARTA *);
  ~MacroGrid();

  void setup();
  int find_storage();
  int create_storage();
  int leaf_level(int);
  cellint ancestor(cellint, int);
  int parse_value(char *, Value &);
  void set_value(Value &, const char *, int, int);
  void refresh_value(Value &);
  void free_value(Value &);
  int add_value(int, const char *, int);
  bigint count_cells();

  void rows(int, int, int, Value *);

  // used by adapt_macro and fix adapt/macro

  struct Head {               // header of one leaf datum sent to an owner
    double boxvol;            // volume of leaf box
    uint64_t boxunits;        // volume of leaf box in cells of the
                              //   finest grid level, see box_units()
    double flowvol;           // flow volume of leaf
    double weight;            // fnum weight of leaf
    cellint key;              // macro cell the leaf contributes to
    cellint subkey;           // child of key the leaf contributes to
    cellint leaf;             // ID of leaf
    int level;                // level of leaf
    int keylevel;             // level of key
    int proc;                 // proc that owns leaf
    int icell;                // local index of leaf on proc
    int flag;                 // 1 if leaf is in group, 0 if not
    int nodata;               // 1 if the leaf has no data of a value,
                              //   see copy_tallies()
    int fresh;                // 1 if the leaf was created since the last
                              //   output of a fix ave/grid value
  };

  int ntally;                 // total # of tally columns of all values
  int nval;                   // # of values
  int dsize;                  // byte size of one leaf datum

  void prepare(int, Value *);
  int exchange(int, cellint *, int *, cellint *, int *, int, int, Value *,
               char *&);
  Head *head(char *, int);
  double *tallies(char *, int);
  double *hasdata(char *, int);
  int combine(char *, int, int, double *, double *, double *);
  void evaluate(int, int, Value *, double **, double **, double **,
                double **);
  void reset_levels(int, int *, int *, int *);
  double box_volume(cellint, int);
  uint64_t box_units(int);
  int tile_check(uint64_t, int);

 private:
  int me,nprocs;
  int *mlevel;                // macro level of owned cells, NULL if none
  int maxrow;                 // allocated length of row arrays
  int *vcol;                  // # of tally columns of each value
  double **rvolpp;            // flow volume and fnum weight of each row
  double **rweightpp;         //   for each value, see combine()
  int maxreg;                 // allocated length of reg
  double **rtally;            // summed tallies of each row

  void grow_rows(int);
  void add_row(cellint, int, int, double *, double *, double, double,
               double);
  int copy_tallies(int, int, Value *, double *, double *);
  void rtally_from_datum(char *, int);
  void init_value(Value &);
  static int compare_head(const void *, const void *);
};

}

#endif

/* ERROR/WARNING messages:

E: Illegal macro grid value

Values must be c_ID, c_ID[N], f_ID, or f_ID[N] with N > 0.

E: Could not find macro grid compute ID %s

Self-explanatory.

E: Could not find macro grid fix ID %s

Self-explanatory.

E: Macro grid compute %s does not compute per-grid info

Self-explanatory.

E: Macro grid compute %s does not post-process its tallies

Only computes whose per-grid values are post-processed from tallies,
e.g. compute grid, thermal/grid, eflux/grid, pflux/grid, sonine/grid,
tvib/grid, can be evaluated on macro cells, also in grid-style
variables output on macro cells.

E: Macro grid fix %s is not fix ave/grid

Only fix ave/grid values of such computes can be evaluated on macro
cells.

E: Macro grid fix ave/grid %s value is not a compute value which post-processes its tallies

The fix ave/grid value must average such a compute value.

E: Macro grid compute %s does not calculate per-grid vector

Self-explanatory.

E: Macro grid compute %s array is accessed out-of-range

Self-explanatory.

E: Macro grid fix %s does not calculate per-grid vector

Self-explanatory.

E: Macro grid fix %s array is accessed out-of-range

Self-explanatory.

E: Custom grid attribute macro_level is not an integer vector

The name macro_level is reserved for the macro grid.

W: %d macro cells do not tile their box and are reset to their grid cells

A macro cell contains a grid cell which must be its own macro cell,
e.g. because surfaces moved into it.  The cells of such macro cells
are now their own macro cells.

*/
