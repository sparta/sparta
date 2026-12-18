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
#include "dump_surf_vtk.h"
#include "vtk_writer.h"
#include "surf.h"
#include "update.h"
#include "domain.h"
#include "memory.h"
#include "error.h"


using namespace SPARTA_NS;

enum{INT,DOUBLE,BIGINT,UINT,BIGUINT,STRING};    // same as Dump
enum{VTK,VTP,VTU,PVTP,PVTU};                    // VTK file formats

/* ---------------------------------------------------------------------- */

DumpSurfVTK::DumpSurfVTK(SPARTA *sparta, int narg, char **arg) :
  DumpSurf(sparta, narg, arg)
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

  // surf element geometry: line (2d) or triangle (3d)

  if (dimension == 3) { ncorner = 3; ngeom = 9; }
  else                { ncorner = 2; ngeom = 4; }

  // determine file format from extension: .vtp, .vtu, or legacy .vtk

  vtk_file_format = -1;
  char *suffix = filename + strlen(filename) - strlen(".vtp");
  if (suffix > filename && strcmp(suffix,".vtp") == 0)
    vtk_file_format = multiproc ? PVTP : VTP;
  else if (suffix > filename && strcmp(suffix,".vtu") == 0)
    vtk_file_format = multiproc ? PVTU : VTU;
  else if (suffix > filename && strcmp(suffix,".vtk") == 0)
    vtk_file_format = VTK;
  if (vtk_file_format < 0)
    error->all(FLERR,"Dump surf/vtk file name must end in .vtk, .vtp "
               "or .vtu");

  if (vtk_file_format == VTK && multiproc)
    error->all(FLERR,"Dump surf/vtk legacy .vtk format does not support "
               "'%' in filename; use .vtu or .vtp");

  if (!multifile)
    error->all(FLERR,"Dump surf/vtk requires '*' in filename for "
               "per-timestep output");

  if (multiproc && VTKWriter::percent_in_directory(filename))
    error->all(FLERR,"Dump surf/vtk '%' must be in the file name, not in "
               "a directory name");

  ndata = size_one;
  setup_vtk_fields();
  augment_geometry_fields();

  // each element is a VTK triangle (3d) or line (2d) with its fields as
  // cell data

  if (filewriter) {
    vtk = new VTKWriter(dimension == 3 ? VTKWriter::TRIANGLE : VTKWriter::LINE,
                        ncorner);
    for (int f = 0; f < (int) fields.size(); f++)
      vtk->add_array(fields[f].name,
                     fields[f].type == DOUBLE ? VTKWriter::FLOAT64 :
                     VTKWriter::INT64,1,VTKWriter::CELL_DATA);
  }
}

/* ---------------------------------------------------------------------- */

DumpSurfVTK::~DumpSurfVTK()
{
  delete vtk;

  // free vformat entries for the appended geometry columns
  // (the DumpSurf destructor only frees [0,nfield) = the user columns)

  for (int i = ndata; i < size_one; i++) {
    delete [] vformat[i];
    vformat[i] = NULL;
  }
}

/* ---------------------------------------------------------------------- */

void DumpSurfVTK::setup_vtk_fields()
{
  std::vector<std::string> names;
  char *copy = new char[strlen(columns)+1];
  strcpy(copy,columns);
  char *tok = strtok(copy," ");
  while (tok) { names.push_back(tok); tok = strtok(NULL," "); }
  delete [] copy;

  if ((int) names.size() != ndata)
    error->all(FLERR,"Dump surf/vtk internal field count mismatch");

  fields.clear();
  for (int i = 0; i < ndata; i++) {
    if (vtype[i] == STRING)
      error->all(FLERR,"Dump surf/vtk does not support string attributes");
    VTKField f;
    f.col = i;
    f.type = vtype[i];
    f.name = names[i];
    fields.push_back(f);
  }
}

/* ----------------------------------------------------------------------
   append ngeom vertex columns to the end of the packed buffer so the
   element geometry travels through the MPI gather and the filewriter can
   rebuild line/triangle vertices in buf2arrays().

   MAINTENANCE NOTE: like DumpGridVTK::augment_geometry_fields(), this grows
   base-owned arrays (size_one, vtype, format_default, format_column_user,
   vformat) and relies on the base destructors' free ranges; ~DumpSurfVTK
   frees the vformat [ndata,size_one) tail.  The geometry pack functions are
   invoked directly in pack(), not stored in pack_choice.  Keep this in
   lock-step with the base dumps' allocation/free behavior.
------------------------------------------------------------------------- */

void DumpSurfVTK::augment_geometry_fields()
{
  int newsize = ndata + ngeom;

  // grow vtype for the appended vertex columns (all DOUBLE); the geometry
  // packers themselves are invoked directly in pack(), not via pack_choice

  int *newvtype = new int[newsize];
  for (int i = 0; i < ndata; i++) newvtype[i] = vtype[i];
  for (int i = ndata; i < newsize; i++) newvtype[i] = DOUBLE;
  delete [] vtype; vtype = newvtype;
  size_one = newsize;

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
    else strcat(format_default,"%g ");
  }
}

/* ---------------------------------------------------------------------- */

void DumpSurfVTK::init_style()
{
  // reuse DumpSurf to resolve compute/fix/variable/custom and build the
  // owned-element lists; multifile is enforced, so no dump file is opened

  DumpSurf::init_style();

  // Float32 coordinates resolve only so much of a box far from the origin

  if (single && !single_checked) {
    single_checked = 1;
    double res = VTKWriter::single_resolution(domain->boxlo,domain->boxhi,
                                              domain->dimension);
    if (res > 0.0 && me == 0) {
      char str[128];
      snprintf(str,128,"Dump surf/vtk with double no resolves coordinates "
               "only to %g",res);
      error->warning(FLERR,str);
    }
  }
}

/* ---------------------------------------------------------------------- */

// the VTK writer manages its own files; see dump_particle_vtk.cpp
void DumpSurfVTK::openfile() {}

void DumpSurfVTK::write_header(bigint ndump)
{
  n_calls_ = 0;
  vtk->reserve(ndump);
}

/* ----------------------------------------------------------------------
   pack the user data columns via the inherited pack functions, then pack
   the appended vertex geometry columns by calling the inherited DumpSurf
   pack methods directly (order must match buf2arrays)
------------------------------------------------------------------------- */

void DumpSurfVTK::pack()
{
  for (int n = 0; n < ndata; n++) (this->*pack_choice[n])(n);

  int g = ndata;
  if (dimension == 3) {
    pack_v1x(g++); pack_v1y(g++); pack_v1z(g++);
    pack_v2x(g++); pack_v2y(g++); pack_v2z(g++);
    pack_v3x(g++); pack_v3y(g++); pack_v3z(g++);
  } else {
    pack_v1x(g++); pack_v1y(g++);
    pack_v2x(g++); pack_v2y(g++);
  }
}

/* ---------------------------------------------------------------------- */

void DumpSurfVTK::write_data(int n, double *mybuf)
{
  ++n_calls_;
  buf2arrays(n,mybuf);
  if (n_calls_ < nclusterprocs) return;

  write_files();
  vtk->clear();
}

/* ---------------------------------------------------------------------- */

void DumpSurfVTK::buf2arrays(int n, double *mybuf)
{
  for (int i = 0; i < n; i++) {
    int base = i*size_one;
    double *g = &mybuf[base+ndata];

    int64_t ids[3];
    if (dimension == 3) {
      ids[0] = vtk->add_point(g[0],g[1],g[2]);
      ids[1] = vtk->add_point(g[3],g[4],g[5]);
      ids[2] = vtk->add_point(g[6],g[7],g[8]);
    } else {
      ids[0] = vtk->add_point(g[0],g[1],0.0);
      ids[1] = vtk->add_point(g[2],g[3],0.0);
    }
    vtk->add_cell(ids);

    for (int f = 0; f < (int) fields.size(); f++) {
      int c = base + fields[f].col;
      if (fields[f].type == DOUBLE)
        vtk->add_value(f,mybuf[c]);
      else
        vtk->add_value(f,(int64_t) ubuf(mybuf[c]).i);
    }
  }
}


/* ----------------------------------------------------------------------
   write the file of my cluster for this timestep, and on proc 0 the
   parallel summary that lists the files of all clusters
   (see DumpParticleVTK::write_files() for the cluster id)
------------------------------------------------------------------------- */

void DumpSurfVTK::write_files()
{
  int id = me;
  if (!(multiproc == 1 && nclusterprocs == 1))
    id = static_cast<int> ((bigint) fileproc * multiproc / nprocs);

  std::string file = VTKWriter::file_name(filename,id,update->ntimestep,
                                         padflag);

  int dataset = (vtk_file_format == VTP || vtk_file_format == PVTP) ?
    VTKWriter::POLYDATA : VTKWriter::UNSTRUCTURED_GRID;

  vtk->set_single(single);

  int flag;
  if (vtk_file_format == VTK) flag = vtk->write_legacy(file.c_str(),dataset,
                                                       binary);
  else flag = vtk->write_xml(file.c_str(),dataset,binary,compress);
  if (flag == 2)
    error->one(FLERR,"Dump surf/vtk mesh is too large for the legacy "
               ".vtk format; use .vtu or .vtp");
  if (flag)
    error->one(FLERR,("Cannot open or write dump surf/vtk file " +
                      file).c_str());

  if (!multiproc || me != 0) return;

  std::string summary =
    VTKWriter::summary_name(filename,update->ntimestep,padflag);
  int npieces = (multiproc == 1 && nclusterprocs == 1) ? nprocs : multiproc;
  std::vector<std::string> pieces =
    VTKWriter::piece_names(filename,npieces,update->ntimestep,padflag);

  if (vtk->write_parallel_xml(summary.c_str(),dataset,pieces))
    error->one(FLERR,("Cannot open or write dump surf/vtk file " +
                      summary).c_str());
}

/* ---------------------------------------------------------------------- */

int DumpSurfVTK::modify_param(int narg, char **arg)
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
  return 0;
}
