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

/* ----------------------------------------------------------------------
   built-in writer for VTK files, used by the dump particle/vtk, grid/vtk
   and surf/vtk styles; needs no VTK library

   a mesh is a list of points plus cells that all have the same VTK cell
   type and number of corners, with named data arrays on the points or the
   cells; its coordinates and FLOAT64 arrays are written as Float64, or as
   Float32 after set_single(1); it can be written as
     legacy .vtk (version 4.2), ASCII or binary (big-endian)
     XML .vtp (PolyData) or .vtu (UnstructuredGrid), ASCII or binary
       (base64, UInt64 headers, zlib compressed if built with SPARTA_ZLIB)
     XML .pvtp/.pvtu parallel summary of per-processor XML pieces
   the file formats are described in "The VTK User's Guide", chapter 19,
   and at https://docs.vtk.org/en/latest/design_documents/VTKFileFormats.html
------------------------------------------------------------------------- */

#ifndef SPARTA_VTK_WRITER_H
#define SPARTA_VTK_WRITER_H

#include "stdio.h"
#include "stdint.h"
#include <string>
#include <vector>

namespace SPARTA_NS {

class VTKWriter {
 public:
  enum{POLYDATA,UNSTRUCTURED_GRID};                 // dataset types
  enum{FLOAT64,INT64,STRING};                       // array types
  enum{POINT_DATA,CELL_DATA};                       // array locations
  enum{VERTEX=1,LINE=3,TRIANGLE=5,PIXEL=8,VOXEL=11};  // VTK cell types

  struct Array {
    std::string name;
    int type;                     // FLOAT64, INT64, STRING
    int ncomp;                    // # of components per tuple (not STRING)
    int location;                 // POINT_DATA or CELL_DATA
    std::vector<double> d;        // FLOAT64 values, ncomp per tuple
    std::vector<int64_t> i;       // INT64 values, ncomp per tuple
    std::vector<std::string> s;   // STRING values, one per tuple
  };

  VTKWriter(int, int);
  int add_array(const std::string &, int, int, int);
  void reserve(int64_t);
  void clear();
  void set_single(int flag) { single = flag; }
  static double single_resolution(const double *, const double *, int);

  // append one point, one cell, or values to array iarray

  int64_t add_point(double x, double y, double z) {
    points.push_back(x); points.push_back(y); points.push_back(z);
    return npoints++;
  }
  void add_cell(const int64_t *ids) {
    for (int k = 0; k < ncorner; k++) connectivity.push_back(ids[k]);
    ncells++;
  }
  void add_value(int iarray, double value)
    { arrays[iarray].d.push_back(value); }
  void add_value(int iarray, int64_t value)
    { arrays[iarray].i.push_back(value); }
  void add_value(int iarray, const std::string &value)
    { arrays[iarray].s.push_back(value); }

  // return 0 on success, 1 if the file cannot be opened or written,
  // 2 if the mesh is too large for legacy format (32-bit cell entries)

  int write_legacy(const char *, int, int) const;
  int write_xml(const char *, int, int, int) const;
  int write_parallel_xml(const char *, int,
                         const std::vector<std::string> &) const;

  // file names of a dump with '%' (proc or cluster ID) and '*' (timestep)

  static std::string file_name(const char *, int, int64_t, int);
  static std::string summary_name(const char *, int64_t, int);
  static std::vector<std::string> piece_names(const char *, int, int64_t,
                                              int);
  static int percent_in_directory(const char *);

 private:
  int celltype;                         // VTK cell type of all cells
  int ncorner;                          // # of corner points per cell
  int single;                           // 1 to write reals as Float32
  int64_t npoints,ncells;
  std::vector<double> points;           // 3 coords per point
  std::vector<int64_t> connectivity;    // ncorner point indices per cell
  std::vector<Array> arrays;

  int64_t ntuples(int) const;
  const char *polydata_section(int) const;

  void legacy_reals(FILE *, const double *, size_t, int) const;
  void legacy_array(FILE *, const Array &, int) const;
  int xml_array(FILE *, const Array &, int, int) const;
  int xml_doubles(FILE *, const char *, int, const double *, size_t,
                  int, int) const;
  int xml_int64s(FILE *, const char *, const int64_t *, size_t, int,
                 int) const;
  int xml_cells(FILE *, int, int, int) const;

  static std::string substitute_percent(const char *, int);
  static std::string substitute_star(const char *, int64_t, int);
};

}

#endif
