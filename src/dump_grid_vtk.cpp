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

#include "mpi.h"
#include "string.h"
#include "stdlib.h"
#include "dump_grid_vtk.h"
#include "vtk_writer.h"
#include "grid.h"
#include "update.h"
#include "domain.h"
#include "memory.h"
#include "error.h"


using namespace SPARTA_NS;

enum{INT,DOUBLE,BIGINT,UINT,BIGUINT,STRING};    // same as Dump
enum{VTK,VTU,PVTU};                             // VTK file formats (grid)

/* ---------------------------------------------------------------------- */

DumpGridVTK::DumpGridVTK(SPARTA *sparta, int narg, char **arg) :
  DumpGrid(sparta, narg, arg)
{
  buffer_allow = 0;
  buffer_flag = 0;

  n_calls_ = 0;
  vtk = NULL;

  // binary XML data is zlib compressed by default if SPARTA has zlib

#ifdef SPARTA_ZLIB
  compress = 1;
#else
  compress = 0;
#endif
  single = 0;
  single_checked = 0;

  // VTK cell geometry: voxel (3d) or pixel (2d)

  if (dimension == 3) { celltype = VTKWriter::VOXEL; ncorner = 8; ngeom = 6; }
  else                { celltype = VTKWriter::PIXEL; ncorner = 4; ngeom = 4; }

  // determine file format from extension: .vtu / .vtk (unstructured only)

  vtk_file_format = -1;
  char *suffix = filename + strlen(filename) - strlen(".vtu");
  if (suffix > filename && strcmp(suffix,".vtu") == 0)
    vtk_file_format = multiproc ? PVTU : VTU;
  else if (suffix > filename && strcmp(suffix,".vtk") == 0)
    vtk_file_format = VTK;
  else if (suffix > filename && strcmp(suffix,".vtp") == 0)
    error->all(FLERR,"Dump grid/vtk does not support .vtp; grid cells are "
               "volumetric, use .vtu");
  if (vtk_file_format < 0)
    error->all(FLERR,"Dump grid/vtk file name must end in .vtk or .vtu");

  if (vtk_file_format == VTK && multiproc)
    error->all(FLERR,"Dump grid/vtk legacy .vtk format does not support "
               "'%' in filename; use .vtu");

  if (!multifile)
    error->all(FLERR,"Dump grid/vtk requires '*' in filename for "
               "per-timestep output");

  if (multiproc && VTKWriter::percent_in_directory(filename))
    error->all(FLERR,"Dump grid/vtk '%' must be in the file name, not in "
               "a directory name");

  // build cell-data field list from the user attributes, then append
  // the box-bound geometry columns to the packed buffer

  ndata = size_one;
  setup_vtk_fields();
  augment_geometry_fields();

  // each cell is a VTK voxel (3d) or pixel (2d) with its fields as cell data

  if (filewriter) {
    vtk = new VTKWriter(celltype,ncorner);
    for (int f = 0; f < (int) fields.size(); f++) {
      int type = VTKWriter::INT64;
      if (fields[f].type == DOUBLE) type = VTKWriter::FLOAT64;
      else if (fields[f].type == STRING) type = VTKWriter::STRING;
      vtk->add_array(fields[f].name,type,1,VTKWriter::CELL_DATA);
    }
  }
}

/* ---------------------------------------------------------------------- */

DumpGridVTK::~DumpGridVTK()
{
  delete vtk;

  // free the vformat entries for the appended geometry columns
  // (the DumpGrid destructor only frees [0,nfield) = the user columns)

  for (int i = ndata; i < size_one; i++) {
    delete [] vformat[i];
    vformat[i] = NULL;
  }
}

/* ----------------------------------------------------------------------
   build one cell-data array descriptor per user data column
------------------------------------------------------------------------- */

void DumpGridVTK::setup_vtk_fields()
{
  std::vector<std::string> names;
  char *copy = new char[strlen(columns)+1];
  strcpy(copy,columns);
  char *tok = strtok(copy," ");
  while (tok) { names.push_back(tok); tok = strtok(NULL," "); }
  delete [] copy;

  if ((int) names.size() != ndata)
    error->all(FLERR,"Dump grid/vtk internal field count mismatch");

  fields.clear();
  for (int i = 0; i < ndata; i++) {
    VTKField f;
    f.col = i;
    f.type = vtype[i];
    f.name = names[i];
    fields.push_back(f);
  }
}

/* ----------------------------------------------------------------------
   append ngeom geometry columns (the cell box bounds) to the end of the
   packed buffer so the geometry travels through the MPI gather and the
   filewriter can rebuild cell corners in buf2arrays().

   MAINTENANCE NOTE: this reaches into and reallocates arrays that are
   allocated and freed by the base classes (Dump / DumpGrid):
     size_one          - grown to ndata+ngeom (drives buf width + pack loop)
     vtype             - grown; freed by ~DumpGrid (delete [] vtype)
     format_default    - rebuilt; freed by ~Dump
     format_column_user- regrown to size_one; freed by ~Dump over [0,size_one)
     vformat           - regrown to size_one; ~DumpGrid frees only [0,nfield),
                         so ~DumpGridVTK frees the [ndata,size_one) tail
   The geometry pack functions are NOT stored in pack_choice (that stays
   size ndata); pack() invokes them directly.  If a base dump changes how it
   allocates or frees any of the above, this and ~DumpGridVTK must be updated
   in lock-step.
------------------------------------------------------------------------- */

void DumpGridVTK::augment_geometry_fields()
{
  int newsize = ndata + ngeom;

  // grow vtype for the appended geometry columns (all DOUBLE); the geometry
  // packers themselves are invoked directly in pack(), not via pack_choice

  int *newvtype = new int[newsize];
  for (int i = 0; i < ndata; i++) newvtype[i] = vtype[i];
  for (int i = ndata; i < newsize; i++) newvtype[i] = DOUBLE;
  delete [] vtype; vtype = newvtype;
  size_one = newsize;

  // resize the format bookkeeping arrays that Dump::init() indexes by size_one

  delete [] vformat;
  vformat = new char*[newsize];
  for (int i = 0; i < newsize; i++) vformat[i] = NULL;

  delete [] format_column_user;
  format_column_user = new char*[newsize];
  for (int i = 0; i < newsize; i++) format_column_user[i] = NULL;

  delete [] format_default;
  format_default = new char[4*newsize+1];
  format_default[0] = '\0';
  for (int i = 0; i < newsize; i++) {
    if (vtype[i] == DOUBLE) strcat(format_default,"%g ");
    else if (vtype[i] == INT) strcat(format_default,"%d ");
    else if (vtype[i] == BIGINT) strcat(format_default,BIGINT_FORMAT " ");
    else if (vtype[i] == UINT) strcat(format_default,"%u ");
    else if (vtype[i] == BIGUINT) strcat(format_default,BIGUINT_FORMAT " ");
    else if (vtype[i] == STRING) strcat(format_default,"%s ");
    else strcat(format_default,"%g ");
  }
}

/* ---------------------------------------------------------------------- */

void DumpGridVTK::init_style()
{
  // reuse DumpGrid to resolve compute/fix/variable/custom and build cpart;
  // multifile is enforced in the constructor, so no dump file is opened here

  DumpGrid::init_style();

  // Float32 coordinates resolve only so much of a box far from the origin

  if (single && !single_checked) {
    single_checked = 1;
    double res = VTKWriter::single_resolution(domain->boxlo,domain->boxhi,
                                              domain->dimension);
    if (res > 0.0 && me == 0) {
      char str[128];
      snprintf(str,128,"Dump grid/vtk with double no resolves coordinates "
               "only to %g",res);
      error->warning(FLERR,str);
    }
  }
}

/* ---------------------------------------------------------------------- */

// the VTK writer manages its own files; see dump_particle_vtk.cpp
void DumpGridVTK::openfile() {}

void DumpGridVTK::write_header(bigint ndump)
{
  n_calls_ = 0;
  vtk->reserve(ndump);
}

/* ----------------------------------------------------------------------
   pack the user data columns via the inherited pack functions, then pack
   the appended box-bound geometry columns by calling the inherited DumpGrid
   pack methods directly (order must match buf2arrays)
   with dump_modify macro yes, pack one row per macro cell, with the box
     of the macro cell as geometry
------------------------------------------------------------------------- */

void DumpGridVTK::pack()
{
  if (macroflag) {
    pack_macro();
    for (int i = 0; i < macro->nrow; i++) {
      double *g = &buf[i*size_one+ndata];
      *g++ = macro->rlo[i][0];
      *g++ = macro->rlo[i][1];
      if (dimension == 3) *g++ = macro->rlo[i][2];
      *g++ = macro->rhi[i][0];
      *g++ = macro->rhi[i][1];
      if (dimension == 3) *g++ = macro->rhi[i][2];
    }
    return;
  }

  for (int n = 0; n < ndata; n++) (this->*pack_choice[n])(n);

  int g = ndata;
  pack_xlo(g++);
  pack_ylo(g++);
  if (dimension == 3) pack_zlo(g++);
  pack_xhi(g++);
  pack_yhi(g++);
  if (dimension == 3) pack_zhi(g++);
}

/* ---------------------------------------------------------------------- */

void DumpGridVTK::write_data(int n, double *mybuf)
{
  ++n_calls_;
  buf2arrays(n,mybuf);
  if (n_calls_ < nclusterprocs) return;

  write_files();
  vtk->clear();
}

/* ---------------------------------------------------------------------- */

void DumpGridVTK::buf2arrays(int n, double *mybuf)
{
  for (int i = 0; i < n; i++) {
    int base = i*size_one;
    double *g = &mybuf[base+ndata];

    int64_t ids[8];
    if (dimension == 3) {
      double xlo=g[0],ylo=g[1],zlo=g[2],xhi=g[3],yhi=g[4],zhi=g[5];
      ids[0] = vtk->add_point(xlo,ylo,zlo);
      ids[1] = vtk->add_point(xhi,ylo,zlo);
      ids[2] = vtk->add_point(xlo,yhi,zlo);
      ids[3] = vtk->add_point(xhi,yhi,zlo);
      ids[4] = vtk->add_point(xlo,ylo,zhi);
      ids[5] = vtk->add_point(xhi,ylo,zhi);
      ids[6] = vtk->add_point(xlo,yhi,zhi);
      ids[7] = vtk->add_point(xhi,yhi,zhi);
    } else {
      double xlo=g[0],ylo=g[1],xhi=g[2],yhi=g[3];
      ids[0] = vtk->add_point(xlo,ylo,0.0);
      ids[1] = vtk->add_point(xhi,ylo,0.0);
      ids[2] = vtk->add_point(xlo,yhi,0.0);
      ids[3] = vtk->add_point(xhi,yhi,0.0);
    }
    vtk->add_cell(ids);

    for (int f = 0; f < (int) fields.size(); f++) {
      int c = base + fields[f].col;
      if (fields[f].type == DOUBLE)
        vtk->add_value(f,mybuf[c]);
      else if (fields[f].type == STRING) {
        // idstr: buf holds the numeric cell ID (ubuf-encoded); convert to the
        // hierarchical string form, mirroring DumpGrid::write_text
        char str[128];   // Grid::id_num2str assumes a 128 byte buffer
        grid->id_num2str((cellint) ubuf(mybuf[c]).i,str);
        vtk->add_value(f,std::string(str));
      } else
        vtk->add_value(f,(int64_t) ubuf(mybuf[c]).i);
    }
  }
}


/* ----------------------------------------------------------------------
   write the file of my cluster for this timestep, and on proc 0 the
   parallel summary that lists the files of all clusters
   (see DumpParticleVTK::write_files() for the cluster id)
------------------------------------------------------------------------- */

void DumpGridVTK::write_files()
{
  int id = me;
  if (!(multiproc == 1 && nclusterprocs == 1))
    id = static_cast<int> ((bigint) fileproc * multiproc / nprocs);

  std::string file = VTKWriter::file_name(filename,id,update->ntimestep,
                                         padflag);

  int dataset = VTKWriter::UNSTRUCTURED_GRID;

  vtk->set_single(single);

  int flag;
  if (vtk_file_format == VTK) flag = vtk->write_legacy(file.c_str(),dataset,
                                                       binary);
  else flag = vtk->write_xml(file.c_str(),dataset,binary,compress);
  if (flag == 2)
    error->one(FLERR,"Dump grid/vtk mesh is too large for the legacy "
               ".vtk format; use .vtu");
  if (flag)
    error->one(FLERR,("Cannot open or write dump grid/vtk file " +
                      file).c_str());

  if (!multiproc || me != 0) return;

  std::string summary =
    VTKWriter::summary_name(filename,update->ntimestep,padflag);
  int npieces = (multiproc == 1 && nclusterprocs == 1) ? nprocs : multiproc;
  std::vector<std::string> pieces =
    VTKWriter::piece_names(filename,npieces,update->ntimestep,padflag);

  if (vtk->write_parallel_xml(summary.c_str(),dataset,pieces))
    error->one(FLERR,("Cannot open or write dump grid/vtk file " +
                      summary).c_str());
}

/* ---------------------------------------------------------------------- */

int DumpGridVTK::modify_param(int narg, char **arg)
{
  if (strcmp(arg[0],"binary") == 0) {
    if (narg < 2) error->all(FLERR,"Illegal dump_modify command");
    if (strcmp(arg[1],"yes") == 0) binary = 1;
    else if (strcmp(arg[1],"no") == 0) binary = 0;
    else error->all(FLERR,"Illegal dump_modify command");
    return 2;
  }
  if (strcmp(arg[0],"double") == 0) {
    if (narg < 2) error->all(FLERR,"Illegal dump_modify command");
    if (strcmp(arg[1],"yes") == 0) single = 0;
    else if (strcmp(arg[1],"no") == 0) single = 1;
    else error->all(FLERR,"Illegal dump_modify command");
    return 2;
  }
  if (strcmp(arg[0],"compress") == 0) {
    if (narg < 2) error->all(FLERR,"Illegal dump_modify command");
    if (strcmp(arg[1],"yes") == 0) compress = 1;
    else if (strcmp(arg[1],"no") == 0) compress = 0;
    else error->all(FLERR,"Illegal dump_modify command");
#ifndef SPARTA_ZLIB
    if (compress)
      error->all(FLERR,"Dump_modify compress yes requires SPARTA to be "
                 "built with zlib");
#endif
    return 2;
  }
  return DumpGrid::modify_param(narg,arg);
}
