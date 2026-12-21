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
   Contributing author: ported from the LAMMPS VTK package (dump_vtk),
   which in turn came from LIGGGHTS (www.liggghts.com).
   Writes SPARTA particle data to VTK files (legacy .vtk, XML .vtp/.vtu,
   parallel .pvtp/.pvtu) for visualization in ParaView/VisIt.
------------------------------------------------------------------------- */

#ifdef DUMP_CLASS

DumpStyle(particle/vtk,DumpParticleVTK)

#else

#ifndef SPARTA_DUMP_PARTICLE_VTK_H
#define SPARTA_DUMP_PARTICLE_VTK_H

#include "dump_particle.h"
#include <string>
#include <vector>

namespace SPARTA_NS {

class DumpParticleVTK : public DumpParticle {
 public:
  DumpParticleVTK(class SPARTA *, int, char **);
  virtual ~DumpParticleVTK();

 protected:
  int vtk_file_format;       // VTK, VTP, VTU, PVTP, PVTU (see cpp enum)

  int gx,gy,gz;              // buf column indices of the x,y,z point coords

  // one output data array per entry (point data)
  //   col   = starting buf column
  //   ncomp = 1 (scalar) or 3 (vector)
  //   type  = INT/BIGINT/DOUBLE (see cpp enum, matches Dump vtype codes)
  //   name  = array name in the VTK file

  struct VTKField {
    int col;
    int ncomp;
    int type;
    std::string name;
  };
  std::vector<VTKField> fields;

  int n_calls_;              // # of write_data() calls for current snapshot
  class VTKWriter *vtk;      // mesh accumulated across write_data() calls
  int compress;              // 1 to zlib compress binary XML data
  int single;                // 1 to write reals as Float32 (double no)
  int single_checked;        // 1 once the Float32 resolution was checked

  void init_style();
  void openfile();
  void write_header(bigint);
  void write_data(int, double *);
  int modify_param(int, char **);

  void setup_vtk_fields();
  void buf2arrays(int, double *);
  void write_files();
};

}

#endif
#endif

/* ERROR/WARNING messages:

E: Dump particle/vtk '%' must be in the file name, not in a directory name

The parallel summary file lists the per-processor files by name, so
they must all be in the directory of the summary file.

E: Dump particle/vtk file name must end in .vtk, .vtp or .vtu

The extension selects the VTK file format, see the dump vtk doc page.

E: Dump particle/vtk requires '*' in filename for per-timestep output

VTK writers create one file per snapshot, so the dump file name must
contain a '*' wildcard.

E: Dump particle/vtk legacy .vtk format does not support '%' in filename; use .vtu or .vtp

The legacy VTK format is single-file only.  Use an XML format (.vtu or
.vtp) for per-processor output.

E: Dump particle/vtk requires x, y, and z attributes

The x, y, z attributes define the VTK point coordinates and must be
included in the attribute list.

E: Dump particle/vtk does not support string attributes

Self-explanatory.

E: Cannot open or write dump particle/vtk file %s

The output file could not be opened or written.  Check that the path
and name are correct and the disk is not full.

E: Dump particle/vtk mesh is too large for the legacy .vtk format; use .vtu or .vtp

The legacy format stores point indices as 32-bit integers.  Use an XML
format for more than about 2 billion particles in one file.

E: Dump_modify compress yes requires SPARTA to be built with zlib

Build SPARTA with the zlib library to compress binary XML VTK files,
see the dump vtk doc page.

W: Dump particle/vtk with double no resolves coordinates only to %g

Float32 resolves about 7 significant digits, which for this box is
coarser than 1e-6 of its size.  Use dump_modify double yes.

*/
