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
   Contributing author: extends the LAMMPS VTK dump concept to SPARTA grid
   cells.  Each owned in-group cell is written as a VTK voxel (3d) or pixel
   (2d) in an unstructured grid, with requested attributes as cell data.
   With dump_modify macro yes, each macro grid cell is written instead.
------------------------------------------------------------------------- */

#ifdef DUMP_CLASS

DumpStyle(grid/vtk,DumpGridVTK)

#else

#ifndef SPARTA_DUMP_GRID_VTK_H
#define SPARTA_DUMP_GRID_VTK_H

#include "dump_grid.h"
#include <string>
#include <vector>

namespace SPARTA_NS {

class DumpGridVTK : public DumpGrid {
 public:
  DumpGridVTK(class SPARTA *, int, char **);
  virtual ~DumpGridVTK();

 protected:
  int vtk_file_format;       // VTK, VTU, PVTU (see cpp enum)

  int ndata;                 // # of user data columns (= original nfield)
  int ngeom;                 // # of appended geometry columns (6 3d / 4 2d)
  int celltype;              // VTKWriter::VOXEL or VTKWriter::PIXEL
  int ncorner;               // 8 (3d) or 4 (2d) corners per cell

  // one cell-data array per user data column
  struct VTKField { int col; int type; std::string name; };
  std::vector<VTKField> fields;

  int n_calls_;
  class VTKWriter *vtk;      // mesh accumulated across write_data() calls
  int compress;              // 1 to zlib compress binary XML data
  int single;                // 1 to write reals as Float32 (double no)
  int single_checked;        // 1 once the Float32 resolution was checked

  void init_style();
  void openfile();
  void write_header(bigint);
  void pack();
  void write_data(int, double *);
  int modify_param(int, char **);

  void augment_geometry_fields();
  void setup_vtk_fields();
  void buf2arrays(int, double *);
  void write_files();
};

}

#endif
#endif

/* ERROR/WARNING messages:

E: Dump grid/vtk '%' must be in the file name, not in a directory name

The parallel summary file lists the per-processor files by name, so
they must all be in the directory of the summary file.

E: Dump grid/vtk file name must end in .vtk or .vtu

The extension selects the VTK file format, see the dump vtk doc page.

E: Dump grid/vtk requires '*' in filename for per-timestep output

VTK writers create one file per snapshot, so the dump file name must
contain a '*' wildcard.

E: Dump grid/vtk does not support .vtp; grid cells are volumetric, use .vtu

Grid cells are written as volumetric VTK voxels/pixels, which require
the unstructured (.vtu) or legacy (.vtk) format.

E: Dump grid/vtk legacy .vtk format does not support '%' in filename; use .vtu

The legacy VTK format is single-file only.  Use .vtu for per-processor
output.

E: Cannot open or write dump grid/vtk file %s

The output file could not be opened or written.  Check that the path
and name are correct and the disk is not full.

E: Dump grid/vtk mesh is too large for the legacy .vtk format; use .vtu

The legacy format stores point indices as 32-bit integers.  Use an XML
format for meshes with more than about 2 billion points.

E: Dump_modify compress yes requires SPARTA to be built with zlib

Build SPARTA with the zlib library to compress binary XML VTK files,
see the dump vtk doc page.

W: Dump grid/vtk with double no resolves coordinates only to %g

Float32 resolves about 7 significant digits, which for this box is
coarser than 1e-6 of its size.  Use dump_modify double yes.

*/
