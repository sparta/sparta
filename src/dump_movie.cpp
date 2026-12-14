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

#include "stdio.h"
#include "stdlib.h"
#include "string.h"
#include "dump_movie.h"
#include "comm.h"
#include "input.h"
#include "error.h"

using namespace SPARTA_NS;

enum{PPM,JPG,PNG};        // multiple files

/* ---------------------------------------------------------------------- */

DumpMovie::DumpMovie(SPARTA *sparta, int narg, char **arg) :
  DumpImage(sparta, narg, arg)
{
  if (multiproc || compressed || multifile)
    error->all(FLERR,"Invalid dump movie filename");

  filetype = PPM;
  bitrate = 2000;
  framerate = 24;
  fp = NULL;
}

/* ----------------------------------------------------------------------
   close the FFmpeg pipe with pclose() so FFmpeg finishes the movie file
   set fp = NULL so ~Dump() does not fclose() the popen() stream
------------------------------------------------------------------------- */

DumpMovie::~DumpMovie()
{
  // use Dump::me, comm may already be deleted when output is destroyed

  if ((me == 0) && (fp != NULL)) {
#if defined(_WIN32)
    _pclose(fp);
#else
    pclose(fp);
#endif
  }
  fp = NULL;
}

/* ---------------------------------------------------------------------- */

void DumpMovie::openfile()
{
  char moviecmd[1024];

  if ((comm->me == 0) && (fp == NULL)) {

#ifdef SPARTA_FFMPEG
    int ncmd = snprintf(moviecmd,1024,"ffmpeg -v error -y -r %.2f -f image2pipe "
                        "-c:v ppm -i - -r 24.0 -b:v %dk %s ",
                        framerate, bitrate, filename);
    if (ncmd < 0 || ncmd >= 1024)
      error->one(FLERR,"Dump movie filename is too long");
#else
    error->one(FLERR,"Support for writing movies not included");
#endif

#if defined(_WIN32)
    fp = _popen(moviecmd,"wb");
#else
    fp = popen(moviecmd,"w");
#endif

    if (fp == NULL) {
      char str[128];
      snprintf(str,128,"Failed to open FFmpeg pipeline to file %s",filename);
      error->one(FLERR,str);
    }
  }
}
/* ---------------------------------------------------------------------- */

void DumpMovie::init_style()
{
  // initialize image style circumventing multifile check

  multifile = 1;
  DumpImage::init_style();
  multifile = 0;
}

/* ---------------------------------------------------------------------- */

int DumpMovie::modify_param(int narg, char **arg)
{
  int n = DumpImage::modify_param(narg,arg);
  if (n) return n;

  if (strcmp(arg[0],"bitrate") == 0) {
    if (narg < 2) error->all(FLERR,"Illegal dump_modify command");
    bitrate = input->inumeric(FLERR,arg[1]);
    if (bitrate <= 0) error->all(FLERR,"Illegal dump_modify command");
    return 2;
  }

  if (strcmp(arg[0],"framerate") == 0) {
    if (narg < 2) error->all(FLERR,"Illegal dump_modify command");
    framerate = input->numeric(FLERR,arg[1]);
    if (!((framerate > 0.1) && (framerate <= 24.0)))
      error->all(FLERR,"Illegal dump_modify framerate command");
    return 2;
  }

  return 0;
}

