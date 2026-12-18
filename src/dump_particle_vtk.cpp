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
   originally from LIGGGHTS (www.liggghts.com).
------------------------------------------------------------------------- */

#include "mpi.h"
#include "string.h"
#include "stdlib.h"
#include "dump_particle_vtk.h"
#include "vtk_writer.h"
#include "update.h"
#include "domain.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;

enum{INT,DOUBLE,BIGINT,UINT,BIGUINT,STRING};    // same as Dump
enum{VTK,VTP,VTU,PVTP,PVTU};                    // VTK file formats

/* ---------------------------------------------------------------------- */

DumpParticleVTK::DumpParticleVTK(SPARTA *sparta, int narg, char **arg) :
  DumpParticle(sparta, narg, arg)
{
  // VTK output uses raw double buffers, not SPARTA's ASCII string buffering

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
  gx = gy = gz = -1;

  // determine which VTK file format from the filename extension
  // .vtk = legacy, .vtp = PolyData, .vtu = UnstructuredGrid
  // multiproc (% in filename) selects the parallel XML variants

  vtk_file_format = -1;
  char *suffix = filename + strlen(filename) - strlen(".vtp");
  if (suffix > filename && strcmp(suffix,".vtp") == 0) {
    vtk_file_format = multiproc ? PVTP : VTP;
  } else if (suffix > filename && strcmp(suffix,".vtu") == 0) {
    vtk_file_format = multiproc ? PVTU : VTU;
  } else if (suffix > filename && strcmp(suffix,".vtk") == 0) {
    vtk_file_format = VTK;
  }
  if (vtk_file_format < 0)
    error->all(FLERR,"Dump particle/vtk file name must end in .vtk, .vtp "
               "or .vtu");

  // legacy .vtk format has no per-proc support (no '%' in filename)
  // without '%', the base class already gathers all procs to proc 0

  if (vtk_file_format == VTK && multiproc)
    error->all(FLERR,"Dump particle/vtk legacy .vtk format does not support "
               "'%' in filename; use .vtu or .vtp");

  // VTK writes one file per timestep, so require '*' in the filename

  if (!multifile)
    error->all(FLERR,"Dump particle/vtk requires '*' in filename for "
               "per-timestep output");

  if (multiproc && VTKWriter::percent_in_directory(filename))
    error->all(FLERR,"Dump particle/vtk '%' must be in the file name, not in "
               "a directory name");

  // locate x,y,z columns and build the list of output data arrays

  setup_vtk_fields();

  // each particle is a VTK vertex cell with its fields as point data

  if (filewriter) {
    vtk = new VTKWriter(VTKWriter::VERTEX,1);
    for (int f = 0; f < (int) fields.size(); f++)
      vtk->add_array(fields[f].name,
                     fields[f].type == DOUBLE ? VTKWriter::FLOAT64 :
                     VTKWriter::INT64,fields[f].ncomp,VTKWriter::POINT_DATA);
  }
}

/* ---------------------------------------------------------------------- */

DumpParticleVTK::~DumpParticleVTK()
{
  delete vtk;
}

/* ----------------------------------------------------------------------
   split the columns string into field names, locate x,y,z point coords,
   and assemble the list of point-data arrays (grouping vx,vy,vz and
   xs,ys,zs into 3-component vectors)
------------------------------------------------------------------------- */

void DumpParticleVTK::setup_vtk_fields()
{
  // tokenize columns (space separated, trailing space) into per-field names

  std::vector<std::string> names;
  char *copy = new char[strlen(columns)+1];
  strcpy(copy,columns);
  char *tok = strtok(copy," ");
  while (tok) { names.push_back(tok); tok = strtok(NULL," "); }
  delete [] copy;

  if ((int) names.size() != size_one)
    error->all(FLERR,"Dump particle/vtk internal field count mismatch");

  for (int i = 0; i < size_one; i++) {
    if (names[i] == "x") gx = i;
    else if (names[i] == "y") gy = i;
    else if (names[i] == "z") gz = i;
  }
  if (gx < 0 || gy < 0 || gz < 0)
    error->all(FLERR,"Dump particle/vtk requires x, y, and z attributes");

  // build data arrays from all non-coordinate columns
  // group consecutive vx,vy,vz and xs,ys,zs (all DOUBLE) into 3-vectors

  fields.clear();
  for (int i = 0; i < size_one; i++) {
    if (i == gx || i == gy || i == gz) continue;

    if (vtype[i] == STRING)
      error->all(FLERR,"Dump particle/vtk does not support string attributes");

    VTKField f;
    f.col = i;
    f.ncomp = 1;
    f.type = vtype[i];
    f.name = names[i];

    if (i+2 < size_one && vtype[i] == DOUBLE &&
        vtype[i+1] == DOUBLE && vtype[i+2] == DOUBLE) {
      if (names[i] == "vx" && names[i+1] == "vy" && names[i+2] == "vz") {
        f.ncomp = 3; f.name = "v"; fields.push_back(f); i += 2; continue;
      }
      if (names[i] == "xs" && names[i+1] == "ys" && names[i+2] == "zs") {
        f.ncomp = 3; f.name = "coords_scaled"; fields.push_back(f); i += 2;
        continue;
      }
    }
    fields.push_back(f);
  }
}

/* ---------------------------------------------------------------------- */

void DumpParticleVTK::init_style()
{
  // reuse DumpParticle to resolve compute/fix/variable/custom pointers
  // multifile is enforced in the constructor, so no dump file is opened here

  DumpParticle::init_style();

  // Float32 coordinates resolve only so much of a box far from the origin

  if (single && !single_checked) {
    single_checked = 1;
    double res = VTKWriter::single_resolution(domain->boxlo,domain->boxhi,
                                              domain->dimension);
    if (res > 0.0 && me == 0) {
      char str[128];
      snprintf(str,128,"Dump particle/vtk with double no resolves coordinates "
               "only to %g",res);
      error->warning(FLERR,str);
    }
  }
}

/* ----------------------------------------------------------------------
   the VTK writer manages its own files, so suppress the base class's
   FILE* handling: openfile() is a no-op (fp stays NULL and Dump::write()
   skips its fflush/fclose), and write_header() resets the per-snapshot
   accumulation counter and allocates the mesh for the ndump entries of
   the file (it is called once per snapshot on the filewriter, just before
   Dump::gather_and_write() drives write_data()).
------------------------------------------------------------------------- */

void DumpParticleVTK::openfile() {}

void DumpParticleVTK::write_header(bigint ndump)
{
  n_calls_ = 0;
  vtk->reserve(ndump);
}

/* ----------------------------------------------------------------------
   accumulate the rows of all procs in my cluster, write the files once
   the last proc's rows arrived
------------------------------------------------------------------------- */

void DumpParticleVTK::write_data(int n, double *mybuf)
{
  ++n_calls_;
  buf2arrays(n,mybuf);
  if (n_calls_ < nclusterprocs) return;

  write_files();
  vtk->clear();
}

/* ----------------------------------------------------------------------
   append the packed rows in mybuf to the accumulating VTK mesh
------------------------------------------------------------------------- */

void DumpParticleVTK::buf2arrays(int n, double *mybuf)
{
  for (int i = 0; i < n; i++) {
    int base = i*size_one;

    int64_t pid = vtk->add_point(mybuf[base+gx],mybuf[base+gy],
                                 mybuf[base+gz]);
    vtk->add_cell(&pid);

    for (int f = 0; f < (int) fields.size(); f++) {
      int c = base + fields[f].col;
      if (fields[f].ncomp == 3) {
        vtk->add_value(f,mybuf[c]);
        vtk->add_value(f,mybuf[c+1]);
        vtk->add_value(f,mybuf[c+2]);
      } else if (fields[f].type == DOUBLE) {
        vtk->add_value(f,mybuf[c]);
      } else {
        vtk->add_value(f,(int64_t) ubuf(mybuf[c]).i);
      }
    }
  }
}

/* ----------------------------------------------------------------------
   write the file of my cluster for this timestep, and on proc 0 the
   .pvtp/.pvtu summary that lists the files of all clusters
------------------------------------------------------------------------- */

void DumpParticleVTK::write_files()
{
  // id = index of my file = cluster index Dump assigned for nfile/fileper
  // fileproc is the 1st proc of my cluster, so fileproc*multiproc/nprocs
  //   reproduces Dump's icluster for both nfile and fileper
  // multiproc = 1 with nclusterprocs = 1 is the default one-file-per-proc case

  int id = me;
  if (!(multiproc == 1 && nclusterprocs == 1))
    id = static_cast<int> ((bigint) fileproc * multiproc / nprocs);

  std::string file = VTKWriter::file_name(filename,id,update->ntimestep,
                                         padflag);

  int dataset = (vtk_file_format == VTU || vtk_file_format == PVTU) ?
    VTKWriter::UNSTRUCTURED_GRID : VTKWriter::POLYDATA;

  vtk->set_single(single);

  int flag;
  if (vtk_file_format == VTK) flag = vtk->write_legacy(file.c_str(),dataset,
                                                       binary);
  else flag = vtk->write_xml(file.c_str(),dataset,binary,compress);
  if (flag == 2)
    error->one(FLERR,"Dump particle/vtk mesh is too large for the legacy "
               ".vtk format; use .vtu or .vtp");
  if (flag)
    error->one(FLERR,("Cannot open or write dump particle/vtk file " +
                      file).c_str());

  if (!multiproc || me != 0) return;

  // the summary names the pieces of all clusters

  std::string summary =
    VTKWriter::summary_name(filename,update->ntimestep,padflag);
  int npieces = (multiproc == 1 && nclusterprocs == 1) ? nprocs : multiproc;
  std::vector<std::string> pieces =
    VTKWriter::piece_names(filename,npieces,update->ntimestep,padflag);

  if (vtk->write_parallel_xml(summary.c_str(),dataset,pieces))
    error->one(FLERR,("Cannot open or write dump particle/vtk file " +
                      summary).c_str());
}

/* ----------------------------------------------------------------------
   dump_modify options: "binary yes/no" toggles VTK binary output,
   everything else is handled by DumpParticle (region, thresh)
------------------------------------------------------------------------- */

int DumpParticleVTK::modify_param(int narg, char **arg)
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
  return DumpParticle::modify_param(narg,arg);
}
