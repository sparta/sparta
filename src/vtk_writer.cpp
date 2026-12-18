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

#include "vtk_writer.h"
#include "string.h"
#include "stdlib.h"
#include "math.h"
#include "float.h"
#include "spatype.h"      // limits.h, inttypes.h with PRId64

#ifdef SPARTA_ZLIB
#include <zlib.h>
#endif

using namespace SPARTA_NS;

// number of values per line in ASCII output

#define LEGACY_PER_LINE 9
#define XML_PER_LINE 6

// zlib compression of binary XML data, in blocks of BLOCKSIZE bytes as
// vtkZLibDataCompressor writes them; level 1 compresses grid data almost
// as well as zlib's default level 6 (4.8x vs 5.7x)

#define BLOCKSIZE 32768
#define ZLIB_LEVEL 1

/* ----------------------------------------------------------------------
   local helpers
------------------------------------------------------------------------- */

static int little_endian()
{
  int one = 1;
  return *((char *) &one) ? 1 : 0;
}

// write n values of nbytes each in big-endian byte order (legacy binary)

static void write_big_endian(FILE *fp, const void *data, size_t nbytes,
                             size_t n)
{
  if (!little_endian()) {
    fwrite(data,nbytes,n,fp);
    return;
  }
  const unsigned char *in = (const unsigned char *) data;
  unsigned char out[8192];
  size_t chunk = sizeof(out) / nbytes;
  for (size_t k = 0; k < n; k += chunk) {
    size_t m = (n-k < chunk) ? n-k : chunk;
    for (size_t j = 0; j < m; j++)
      for (size_t b = 0; b < nbytes; b++)
        out[j*nbytes + b] = in[(k+j)*nbytes + nbytes-1-b];
    fwrite(out,nbytes,m,fp);
  }
}

/* ----------------------------------------------------------------------
   ASCII form of reals: the shortest of %.15g, %.16g, %.17g that reads
   back as the same double, or with single = 1 the shortest of %.6g to
   %.9g that reads back as the same float; a direct-mapped cache of recent
   values saves the formatting for repeated values such as the shared
   corner coordinates of grid cells
------------------------------------------------------------------------- */

class RealFormat {
 public:
  RealFormat(int single_caller) : single(single_caller), bits(NCACHE,0),
    valid(NCACHE,0), str(NCACHE*SIZE) {}
  const char *operator()(double value) {
    uint64_t key;
    memcpy(&key,&value,sizeof(double));
    size_t slot = (key ^ (key >> 29) ^ (key >> 41)) & (NCACHE-1);
    char *s = &str[slot*SIZE];
    if (valid[slot] && bits[slot] == key) return s;
    if (single) format_float(s,(float) value);
    else format_double(s,value);
    bits[slot] = key;
    valid[slot] = 1;
    return s;
  }
 private:
  enum{NCACHE = 4096, SIZE = 32};
  int single;
  std::vector<uint64_t> bits;
  std::vector<char> valid;
  std::vector<char> str;

  static void format_double(char *s, double value) {
    for (int precision = 15; precision < 17; precision++) {
      snprintf(s,SIZE,"%.*g",precision,value);
      if (strtod(s,NULL) == value) return;
    }
    snprintf(s,SIZE,"%.17g",value);
  }
  static void format_float(char *s, float value) {
    for (int precision = 6; precision < 9; precision++) {
      snprintf(s,SIZE,"%.*g",precision,(double) value);
      if (strtof(s,NULL) == value) return;
    }
    snprintf(s,SIZE,"%.9g",(double) value);
  }
};

// legacy format: VTK escapes characters that would break the
// whitespace-separated syntax as %XX, see vtkDataWriter::EncodeString()

static std::string legacy_encode(const std::string &in)
{
  std::string out;
  char hex[4];
  for (size_t k = 0; k < in.size(); k++) {
    unsigned char c = in[k];
    if (c <= ' ' || c > '~' || c == '%') {
      snprintf(hex,4,"%%%02X",c);
      out += hex;
    } else out += c;
  }
  return out;
}

static std::string xml_escape(const std::string &in)
{
  std::string out;
  for (size_t k = 0; k < in.size(); k++) {
    char c = in[k];
    if (c == '&') out += "&amp;";
    else if (c == '<') out += "&lt;";
    else if (c == '>') out += "&gt;";
    else if (c == '"') out += "&quot;";
    else if (c == '\'') out += "&apos;";
    else out += c;
  }
  return out;
}

/* ----------------------------------------------------------------------
   base64 encoder for XML binary data; VTK reads the UInt64 byte count
   header and the data that follow it as one continuous base64 stream
------------------------------------------------------------------------- */

class Base64 {
 public:
  Base64(FILE *f) : fp(f), nin(0), nout(0) {}
  ~Base64() { finish(); }
  void add(const void *data, size_t n) {
    const unsigned char *p = (const unsigned char *) data;
    size_t k = 0;
    while (nin && nin < 3 && k < n) in[nin++] = p[k++];
    if (nin == 3) encode(in,3);
    for (; k+3 <= n; k += 3) encode(&p[k],3);
    while (k < n) in[nin++] = p[k++];
  }
  void finish() {
    if (nin) encode(in,nin);
    if (nout) fwrite(out,1,nout,fp);
    nout = 0;
  }
 private:
  FILE *fp;
  unsigned char in[3];
  int nin;
  char out[8192];
  size_t nout;
  void encode(const unsigned char *b, int n) {
    static const char table[] =
      "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    unsigned char b0 = b[0];
    unsigned char b1 = n > 1 ? b[1] : 0;
    unsigned char b2 = n > 2 ? b[2] : 0;
    out[nout++] = table[b0 >> 2];
    out[nout++] = table[((b0 & 0x03) << 4) | (b1 >> 4)];
    out[nout++] = n > 1 ? table[((b1 & 0x0f) << 2) | (b2 >> 6)] : '=';
    out[nout++] = n > 2 ? table[b2 & 0x3f] : '=';
    nin = 0;
    if (nout == sizeof(out)) {
      fwrite(out,1,nout,fp);
      nout = 0;
    }
  }
};

/* ----------------------------------------------------------------------
   write nbytes of data as the content of a binary XML DataArray
   uncompressed: base64 of a UInt64 byte count followed by the data
   zlib: base64 of the UInt64 header [# of blocks, block size, size of
     the last block if partial else 0, compressed size of each block],
     then base64 of the compressed blocks, as two separate streams
   return 1 if zlib fails to compress, else 0
------------------------------------------------------------------------- */

static int write_binary(FILE *fp, const void *data, uint64_t nbytes,
                         int compress)
{
#ifdef SPARTA_ZLIB
  if (compress) {
    const unsigned char *in = (const unsigned char *) data;
    uint64_t nblocks = (nbytes + BLOCKSIZE-1) / BLOCKSIZE;
    std::vector<uint64_t> header(3+nblocks);
    header[0] = nblocks;
    header[1] = BLOCKSIZE;
    header[2] = nbytes % BLOCKSIZE;

    std::vector<unsigned char> out;
    for (uint64_t b = 0; b < nblocks; b++) {
      uLong n = (b < nblocks-1 || header[2] == 0) ? BLOCKSIZE : header[2];
      uLongf ncomp = compressBound(n);
      size_t offset = out.size();
      out.resize(offset + ncomp);
      if (compress2(&out[offset],&ncomp,&in[b*BLOCKSIZE],n,ZLIB_LEVEL) != Z_OK)
        return 1;
      out.resize(offset + ncomp);
      header[3+b] = ncomp;
    }

    Base64 b64header(fp);
    b64header.add(header.data(),header.size()*sizeof(uint64_t));
    b64header.finish();
    Base64 b64data(fp);
    b64data.add(out.data(),out.size());
    b64data.finish();
    fprintf(fp,"\n");
    return 0;
  }
#else
  (void) compress;    // write_xml() sets compress = 0 without zlib
#endif
  Base64 b64(fp);
  b64.add(&nbytes,sizeof(uint64_t));
  b64.add(data,nbytes);
  b64.finish();
  fprintf(fp,"\n");
  return 0;
}

/* ----------------------------------------------------------------------
   celltype = VTK cell type of every cell, ncorner = points per cell
------------------------------------------------------------------------- */

VTKWriter::VTKWriter(int celltype_caller, int ncorner_caller) :
  celltype(celltype_caller), ncorner(ncorner_caller), single(0), npoints(0),
  ncells(0)
{
}

/* ----------------------------------------------------------------------
   resolution of Float32 coordinates in the box lo to hi in dim dimensions
   if it is coarser than 1e-6 of the box, else 0.0; Float32 resolves about
   1 part in 1e7 of a coordinate, so a small box far from the origin loses
   resolution in single precision
------------------------------------------------------------------------- */

double VTKWriter::single_resolution(const double *lo, const double *hi,
                                    int dim)
{
  double maxcoord = 0.0;
  double length = 0.0;
  for (int i = 0; i < dim; i++) {
    if (fabs(lo[i]) > maxcoord) maxcoord = fabs(lo[i]);
    if (fabs(hi[i]) > maxcoord) maxcoord = fabs(hi[i]);
    if (hi[i]-lo[i] > length) length = hi[i]-lo[i];
  }
  double resolution = maxcoord * FLT_EPSILON;
  if (resolution <= 1.0e-6 * length) return 0.0;
  return resolution;
}

/* ----------------------------------------------------------------------
   define a data array, return its index for add_value()
   type = FLOAT64, INT64 or STRING (STRING needs ncomp = 1)
   location = POINT_DATA or CELL_DATA
------------------------------------------------------------------------- */

int VTKWriter::add_array(const std::string &name, int type, int ncomp,
                         int location)
{
  Array a;
  a.name = name;
  a.type = type;
  a.ncomp = (type == STRING) ? 1 : ncomp;
  a.location = location;
  arrays.push_back(a);
  return (int) arrays.size() - 1;
}

/* ----------------------------------------------------------------------
   allocate the mesh of n cells at once, each with ncorner points of its
   own as the dumps add them, so it does not grow by reallocation
------------------------------------------------------------------------- */

void VTKWriter::reserve(int64_t n)
{
  points.reserve(3*ncorner*n);
  connectivity.reserve(ncorner*n);
  for (size_t k = 0; k < arrays.size(); k++) {
    Array &a = arrays[k];
    int64_t ntuple = (a.location == POINT_DATA) ? ncorner*n : n;
    if (a.type == FLOAT64) a.d.reserve(ntuple*a.ncomp);
    else if (a.type == INT64) a.i.reserve(ntuple*a.ncomp);
    else a.s.reserve(ntuple);
  }
}

/* ----------------------------------------------------------------------
   drop all points, cells and array values and free their memory, keep
   the array definitions; a dump keeps its writer from one snapshot to
   the next, so clear() alone would hold the largest mesh for the run
------------------------------------------------------------------------- */

void VTKWriter::clear()
{
  npoints = ncells = 0;
  std::vector<double>().swap(points);
  std::vector<int64_t>().swap(connectivity);
  for (size_t k = 0; k < arrays.size(); k++) {
    std::vector<double>().swap(arrays[k].d);
    std::vector<int64_t>().swap(arrays[k].i);
    std::vector<std::string>().swap(arrays[k].s);
  }
}

/* ---------------------------------------------------------------------- */

int64_t VTKWriter::ntuples(int location) const
{
  return (location == POINT_DATA) ? npoints : ncells;
}

/* ----------------------------------------------------------------------
   PolyData section that holds cells of celltype
------------------------------------------------------------------------- */

const char *VTKWriter::polydata_section(int legacy) const
{
  if (celltype == VERTEX) return legacy ? "VERTICES" : "Verts";
  if (celltype == LINE) return legacy ? "LINES" : "Lines";
  return legacy ? "POLYGONS" : "Polys";
}

/* ----------------------------------------------------------------------
   substitute the first '%' in name with id
------------------------------------------------------------------------- */

std::string VTKWriter::substitute_percent(const char *name, int id)
{
  std::string str = name;
  size_t pos = str.find('%');
  if (pos == std::string::npos) return str;
  char idstr[16];
  snprintf(idstr,16,"%d",id);
  return str.substr(0,pos) + idstr + str.substr(pos+1);
}

/* ----------------------------------------------------------------------
   substitute the first '*' in name with the timestep,
   zero-padded to padflag digits if padflag > 0, as Dump::openfile() does
------------------------------------------------------------------------- */

std::string VTKWriter::substitute_star(const char *name, int64_t ntimestep,
                                       int padflag)
{
  std::string str = name;
  size_t pos = str.find('*');
  if (pos == std::string::npos) return str;
  char step[32];
  if (padflag == 0) snprintf(step,32,"%" PRId64,ntimestep);
  else snprintf(step,32,"%0*" PRId64,padflag,ntimestep);
  return str.substr(0,pos) + step + str.substr(pos+1);
}

/* ----------------------------------------------------------------------
   name of the file of piece id at ntimestep for dump file name filename
------------------------------------------------------------------------- */

std::string VTKWriter::file_name(const char *filename, int id,
                                 int64_t ntimestep, int padflag)
{
  return substitute_star(substitute_percent(filename,id).c_str(),
                         ntimestep,padflag);
}

/* ----------------------------------------------------------------------
   name of the .pvtp/.pvtu summary of a filename with '%' and a .vtp/.vtu
   extension: the '%' removed and a "p" put in front of the extension
------------------------------------------------------------------------- */

std::string VTKWriter::summary_name(const char *filename, int64_t ntimestep,
                                    int padflag)
{
  std::string summary = filename;
  summary.erase(summary.find('%'),1);
  summary.insert(summary.rfind('.')+1,"p");
  return substitute_star(summary.c_str(),ntimestep,padflag);
}

/* ----------------------------------------------------------------------
   names of the npieces piece files as the summary lists them, i.e.
   relative to its directory, which is the directory of every piece
------------------------------------------------------------------------- */

std::vector<std::string> VTKWriter::piece_names(const char *filename,
                                                int npieces,
                                                int64_t ntimestep,
                                                int padflag)
{
  std::vector<std::string> pieces;
  for (int i = 0; i < npieces; i++) {
    std::string piece = file_name(filename,i,ntimestep,padflag);
    size_t pos = piece.find_last_of("/\\");
    if (pos != std::string::npos) piece = piece.substr(pos+1);
    pieces.push_back(piece);
  }
  return pieces;
}

/* ----------------------------------------------------------------------
   return 1 if the '%' of filename is in its directory part: the pieces
   would be in other directories than the summary, which lists them by
   their names only
------------------------------------------------------------------------- */

int VTKWriter::percent_in_directory(const char *filename)
{
  std::string name = filename;
  size_t percent = name.find('%');
  size_t slash = name.find_last_of("/\\");
  return (percent != std::string::npos && slash != std::string::npos &&
          percent < slash) ? 1 : 0;
}

/* ----------------------------------------------------------------------
   write the mesh as a legacy VTK file (version 4.2)
   dataset = POLYDATA or UNSTRUCTURED_GRID
   binary = 1 for big-endian binary data, 0 for ASCII
   legacy cell lists use 32-bit ints, return 2 if the mesh needs more
------------------------------------------------------------------------- */

int VTKWriter::write_legacy(const char *file, int dataset, int binary) const
{
  int64_t cellsize = ncells * (ncorner+1);
  if (npoints > INT_MAX || cellsize > INT_MAX) return 2;

  FILE *fp = fopen(file,"wb");
  if (!fp) return 1;
  setvbuf(fp,NULL,_IOFBF,1 << 20);

  fprintf(fp,"# vtk DataFile Version 4.2\n");
  fprintf(fp,"Generated by SPARTA\n");
  fprintf(fp,"%s\n",binary ? "BINARY" : "ASCII");
  fprintf(fp,"DATASET %s\n",
          dataset == POLYDATA ? "POLYDATA" : "UNSTRUCTURED_GRID");

  // points

  fprintf(fp,"POINTS %" PRId64 " %s\n",npoints,single ? "float" : "double");
  legacy_reals(fp,points.data(),points.size(),binary);

  // cells, each as its corner count followed by its point indices
  // an empty mesh has no cell section: VTK's reader fails on a
  // "VERTICES 0 0" line, while the data sections that follow keep the
  // array names of the mesh for a time series in ParaView

  if (ncells > 0) {
    if (dataset == POLYDATA)
      fprintf(fp,"%s %" PRId64 " %" PRId64 "\n",polydata_section(1),
              ncells,cellsize);
    else
      fprintf(fp,"CELLS %" PRId64 " %" PRId64 "\n",ncells,cellsize);

    for (int64_t c = 0; c < ncells; c++) {
      const int64_t *ids = &connectivity[c*ncorner];
      if (binary) {
        int row[9];
        row[0] = ncorner;
        for (int k = 0; k < ncorner; k++) row[k+1] = (int) ids[k];
        write_big_endian(fp,row,sizeof(int),ncorner+1);
      } else {
        fprintf(fp,"%d",ncorner);
        for (int k = 0; k < ncorner; k++) fprintf(fp," %" PRId64,ids[k]);
        fprintf(fp,"\n");
      }
    }
    if (binary) fprintf(fp,"\n");

    if (dataset == UNSTRUCTURED_GRID) {
      fprintf(fp,"CELL_TYPES %" PRId64 "\n",ncells);
      for (int64_t c = 0; c < ncells; c++) {
        if (binary) write_big_endian(fp,&celltype,sizeof(int),1);
        else fprintf(fp,"%d\n",celltype);
      }
      if (binary) fprintf(fp,"\n");
    }
  }

  // point data, then cell data, each as one field of named arrays

  for (int location = POINT_DATA; location <= CELL_DATA; location++) {
    int count = 0;
    for (size_t a = 0; a < arrays.size(); a++)
      if (arrays[a].location == location) count++;
    if (count == 0) continue;

    fprintf(fp,"%s %" PRId64 "\n",
            location == POINT_DATA ? "POINT_DATA" : "CELL_DATA",
            ntuples(location));
    fprintf(fp,"FIELD FieldData %d\n",count);
    for (size_t a = 0; a < arrays.size(); a++)
      if (arrays[a].location == location) legacy_array(fp,arrays[a],binary);
  }

  int err = ferror(fp);
  if (fclose(fp) || err) return 1;
  return 0;
}

/* ----------------------------------------------------------------------
   write n reals of a legacy file as doubles, or as floats if single
------------------------------------------------------------------------- */

void VTKWriter::legacy_reals(FILE *fp, const double *values, size_t n,
                             int binary) const
{
  if (binary) {
    if (!single) write_big_endian(fp,values,sizeof(double),n);
    else {
      float chunk[1024];
      for (size_t k = 0; k < n; k += 1024) {
        size_t m = (n-k < 1024) ? n-k : 1024;
        for (size_t j = 0; j < m; j++) chunk[j] = (float) values[k+j];
        write_big_endian(fp,chunk,sizeof(float),m);
      }
    }
    fprintf(fp,"\n");
    return;
  }

  RealFormat format(single);
  for (size_t k = 0; k < n; k++) {
    fputs(format(values[k]),fp);
    fputc((k+1) % LEGACY_PER_LINE && k+1 < n ? ' ' : '\n',fp);
  }
}

/* ----------------------------------------------------------------------
   write one array of a legacy FIELD
------------------------------------------------------------------------- */

void VTKWriter::legacy_array(FILE *fp, const Array &a, int binary) const
{
  int64_t n = ntuples(a.location);
  const char *type = single ? "float" : "double";
  if (a.type == INT64) type = "vtktypeint64";
  else if (a.type == STRING) type = "string";
  fprintf(fp,"%s %d %" PRId64 " %s\n",legacy_encode(a.name).c_str(),
          a.ncomp,n,type);

  if (a.type == STRING) {

    // binary: each string is preceded by its length, in 1, 2 or 4 bytes
    // whose top 2 bits say how many, as vtkDataWriter writes them

    for (int64_t k = 0; k < n; k++) {
      const std::string &s = a.s[k];
      if (binary) {
        uint32_t len = s.size();
        if (len < (1u << 6)) {
          unsigned char head = (3u << 6) | len;
          fwrite(&head,1,1,fp);
        } else if (len < (1u << 14)) {
          uint16_t head = (2u << 14) | len;
          write_big_endian(fp,&head,2,1);
        } else {
          uint32_t head = (1u << 30) | len;
          write_big_endian(fp,&head,4,1);
        }
        fwrite(s.data(),1,len,fp);
      } else fprintf(fp,"%s\n",legacy_encode(s).c_str());
    }
    if (binary) fprintf(fp,"\n");
    return;
  }

  size_t nvalues = n * a.ncomp;
  if (a.type == FLOAT64) {
    legacy_reals(fp,a.d.data(),nvalues,binary);
    return;
  }

  if (binary) {
    write_big_endian(fp,a.i.data(),8,nvalues);
    fprintf(fp,"\n");
    return;
  }

  char str[32];
  for (size_t k = 0; k < nvalues; k++) {
    snprintf(str,32,"%" PRId64,a.i[k]);
    fputs(str,fp);
    fputc((k+1) % LEGACY_PER_LINE && k+1 < nvalues ? ' ' : '\n',fp);
  }
}

/* ----------------------------------------------------------------------
   write the mesh as an XML VTK file
   dataset = POLYDATA (.vtp) or UNSTRUCTURED_GRID (.vtu)
   binary = 1 for inline base64 data, 0 for ASCII
   compress = 1 to compress binary data with zlib, ignored without
     SPARTA_ZLIB
   return 1 also if zlib fails, as the file is then incomplete
------------------------------------------------------------------------- */

int VTKWriter::write_xml(const char *file, int dataset, int binary,
                         int compress) const
{
#ifndef SPARTA_ZLIB
  compress = 0;
#endif

  FILE *fp = fopen(file,"wb");
  if (!fp) return 1;
  setvbuf(fp,NULL,_IOFBF,1 << 20);

  const char *type = (dataset == POLYDATA) ? "PolyData" : "UnstructuredGrid";

  fprintf(fp,"<?xml version=\"1.0\"?>\n");
  fprintf(fp,"<VTKFile type=\"%s\" version=\"1.0\" byte_order=\"%s\" "
          "header_type=\"UInt64\"",
          type,little_endian() ? "LittleEndian" : "BigEndian");
  if (binary && compress)
    fprintf(fp," compressor=\"vtkZLibDataCompressor\"");
  fprintf(fp,">\n");
  fprintf(fp,"  <%s>\n",type);

  if (dataset == POLYDATA) {
    fprintf(fp,"    <Piece NumberOfPoints=\"%" PRId64 "\"",npoints);
    const char *sections[4] = {"Verts","Lines","Strips","Polys"};
    for (int k = 0; k < 4; k++)
      fprintf(fp," NumberOf%s=\"%" PRId64 "\"",sections[k],
              strcmp(sections[k],polydata_section(0)) ? (int64_t) 0 : ncells);
    fprintf(fp,">\n");
  } else
    fprintf(fp,"    <Piece NumberOfPoints=\"%" PRId64 "\" "
            "NumberOfCells=\"%" PRId64 "\">\n",npoints,ncells);

  int zerr = 0;
  for (int location = POINT_DATA; location <= CELL_DATA; location++) {
    const char *tag = (location == POINT_DATA) ? "PointData" : "CellData";
    fprintf(fp,"      <%s>\n",tag);
    for (size_t a = 0; a < arrays.size(); a++)
      if (arrays[a].location == location)
        zerr |= xml_array(fp,arrays[a],binary,compress);
    fprintf(fp,"      </%s>\n",tag);
  }

  fprintf(fp,"      <Points>\n");
  zerr |= xml_doubles(fp,"Points",3,points.data(),points.size(),binary,
                      compress);
  fprintf(fp,"      </Points>\n");

  zerr |= xml_cells(fp,dataset,binary,compress);

  fprintf(fp,"    </Piece>\n");
  fprintf(fp,"  </%s>\n",type);
  fprintf(fp,"</VTKFile>\n");

  int err = ferror(fp);
  if (fclose(fp) || err || zerr) return 1;
  return 0;
}

/* ----------------------------------------------------------------------
   write the cell connectivity: a Cells section for UnstructuredGrid,
   Verts, Lines, Strips and Polys sections for PolyData
------------------------------------------------------------------------- */

int VTKWriter::xml_cells(FILE *fp, int dataset, int binary,
                         int compress) const
{
  std::vector<int64_t> offsets(ncells);
  for (int64_t c = 0; c < ncells; c++) offsets[c] = (c+1) * ncorner;

  int err = 0;
  if (dataset == UNSTRUCTURED_GRID) {
    fprintf(fp,"      <Cells>\n");
    err |= xml_int64s(fp,"connectivity",connectivity.data(),
                      connectivity.size(),binary,compress);
    err |= xml_int64s(fp,"offsets",offsets.data(),offsets.size(),binary,
                      compress);

    fprintf(fp,"        <DataArray type=\"UInt8\" Name=\"types\" "
            "format=\"%s\">\n",binary ? "binary" : "ascii");
    if (binary) {
      std::vector<unsigned char> types(ncells,(unsigned char) celltype);
      err |= write_binary(fp,types.data(),types.size(),compress);
    } else {
      for (int64_t c = 0; c < ncells; c++)
        fprintf(fp,"%d%c",celltype,
                (c+1) % XML_PER_LINE && c+1 < ncells ? ' ' : '\n');
    }
    fprintf(fp,"        </DataArray>\n");
    fprintf(fp,"      </Cells>\n");
    return err;
  }

  const char *sections[4] = {"Verts","Lines","Strips","Polys"};
  for (int k = 0; k < 4; k++) {
    int mine = (strcmp(sections[k],polydata_section(0)) == 0);
    fprintf(fp,"      <%s>\n",sections[k]);
    err |= xml_int64s(fp,"connectivity",connectivity.data(),
                      mine ? connectivity.size() : 0,binary,compress);
    err |= xml_int64s(fp,"offsets",offsets.data(),
                      mine ? offsets.size() : 0,binary,compress);
    fprintf(fp,"      </%s>\n",sections[k]);
  }
  return err;
}

/* ----------------------------------------------------------------------
   write one data array of point or cell data
------------------------------------------------------------------------- */

int VTKWriter::xml_array(FILE *fp, const Array &a, int binary,
                         int compress) const
{
  int64_t n = ntuples(a.location);

  if (a.type == FLOAT64)
    return xml_doubles(fp,a.name.c_str(),a.ncomp,a.d.data(),n*a.ncomp,
                       binary,compress);

  int err = 0;

  if (a.type == INT64) {
    std::string name = xml_escape(a.name);
    fprintf(fp,"        <DataArray type=\"Int64\" Name=\"%s\"",name.c_str());
    if (a.ncomp > 1) fprintf(fp," NumberOfComponents=\"%d\"",a.ncomp);
    fprintf(fp," format=\"%s\">\n",binary ? "binary" : "ascii");
    size_t nvalues = n * a.ncomp;
    if (binary)
      err = write_binary(fp,a.i.data(),nvalues*sizeof(int64_t),compress);
    else {
      for (size_t k = 0; k < nvalues; k++)
        fprintf(fp,"%" PRId64 "%c",a.i[k],
                (k+1) % XML_PER_LINE && k+1 < nvalues ? ' ' : '\n');
    }
    fprintf(fp,"        </DataArray>\n");
    return err;
  }

  // string array: the characters of every string, each string ended by a
  // NUL byte, written as decimal byte values (ASCII) or as base64

  fprintf(fp,"        <Array type=\"String\" Name=\"%s\" format=\"%s\">\n",
          xml_escape(a.name).c_str(),binary ? "binary" : "ascii");
  if (binary) {
    std::string bytes;
    for (int64_t k = 0; k < n; k++)
      bytes.append(a.s[k].c_str(),a.s[k].size()+1);
    err = write_binary(fp,bytes.data(),bytes.size(),compress);
  } else {
    for (int64_t k = 0; k < n; k++) {
      const std::string &s = a.s[k];
      for (size_t c = 0; c < s.size(); c++)
        fprintf(fp,"%d ",(int) (unsigned char) s[c]);
      fprintf(fp,"0\n");
    }
  }
  fprintf(fp,"        </Array>\n");
  return err;
}

/* ----------------------------------------------------------------------
   write a Float64 DataArray of n values with ncomp components per tuple,
   or a Float32 one if single
------------------------------------------------------------------------- */

int VTKWriter::xml_doubles(FILE *fp, const char *name, int ncomp,
                           const double *values, size_t n,
                           int binary, int compress) const
{
  fprintf(fp,"        <DataArray type=\"%s\" Name=\"%s\"",
          single ? "Float32" : "Float64",xml_escape(name).c_str());
  if (ncomp > 1) fprintf(fp," NumberOfComponents=\"%d\"",ncomp);
  fprintf(fp," format=\"%s\">\n",binary ? "binary" : "ascii");

  int err = 0;
  if (binary && !single)
    err = write_binary(fp,values,n*sizeof(double),compress);
  else if (binary) {
    std::vector<float> floats(values,values+n);
    err = write_binary(fp,floats.data(),n*sizeof(float),compress);
  } else {
    RealFormat format(single);
    for (size_t k = 0; k < n; k++) {
      fputs(format(values[k]),fp);
      fputc((k+1) % XML_PER_LINE && k+1 < n ? ' ' : '\n',fp);
    }
  }
  fprintf(fp,"        </DataArray>\n");
  return err;
}

/* ----------------------------------------------------------------------
   write an Int64 DataArray of n values with one component
------------------------------------------------------------------------- */

int VTKWriter::xml_int64s(FILE *fp, const char *name, const int64_t *values,
                          size_t n, int binary, int compress) const
{
  fprintf(fp,"        <DataArray type=\"Int64\" Name=\"%s\" format=\"%s\">\n",
          name,binary ? "binary" : "ascii");
  int err = 0;
  if (binary) err = write_binary(fp,values,n*sizeof(int64_t),compress);
  else {
    for (size_t k = 0; k < n; k++)
      fprintf(fp,"%" PRId64 "%c",values[k],
              (k+1) % XML_PER_LINE && k+1 < n ? ' ' : '\n');
  }
  fprintf(fp,"        </DataArray>\n");
  return err;
}

/* ----------------------------------------------------------------------
   write the .pvtp/.pvtu summary of XML pieces written by write_xml()
   it lists the arrays of this writer and the piece file names, relative
   to the directory of the summary file
------------------------------------------------------------------------- */

int VTKWriter::write_parallel_xml(const char *file, int dataset,
                                  const std::vector<std::string> &pieces)
  const
{
  FILE *fp = fopen(file,"wb");
  if (!fp) return 1;
  setvbuf(fp,NULL,_IOFBF,1 << 20);

  const char *type =
    (dataset == POLYDATA) ? "PPolyData" : "PUnstructuredGrid";
  const char *real = single ? "Float32" : "Float64";

  fprintf(fp,"<?xml version=\"1.0\"?>\n");
  fprintf(fp,"<VTKFile type=\"%s\" version=\"1.0\" byte_order=\"%s\" "
          "header_type=\"UInt64\">\n",
          type,little_endian() ? "LittleEndian" : "BigEndian");
  fprintf(fp,"  <%s GhostLevel=\"0\">\n",type);

  for (int location = POINT_DATA; location <= CELL_DATA; location++) {
    const char *tag = (location == POINT_DATA) ? "PPointData" : "PCellData";
    fprintf(fp,"    <%s>\n",tag);
    for (size_t k = 0; k < arrays.size(); k++) {
      const Array &a = arrays[k];
      if (a.location != location) continue;
      std::string name = xml_escape(a.name);
      if (a.type == STRING)
        fprintf(fp,"      <PArray type=\"String\" Name=\"%s\"/>\n",
                name.c_str());
      else {
        fprintf(fp,"      <PDataArray type=\"%s\" Name=\"%s\"",
                a.type == FLOAT64 ? real : "Int64",name.c_str());
        if (a.ncomp > 1) fprintf(fp," NumberOfComponents=\"%d\"",a.ncomp);
        fprintf(fp,"/>\n");
      }
    }
    fprintf(fp,"    </%s>\n",tag);
  }

  fprintf(fp,"    <PPoints>\n");
  fprintf(fp,"      <PDataArray type=\"%s\" Name=\"Points\" "
          "NumberOfComponents=\"3\"/>\n",real);
  fprintf(fp,"    </PPoints>\n");

  for (size_t k = 0; k < pieces.size(); k++)
    fprintf(fp,"    <Piece Source=\"%s\"/>\n",xml_escape(pieces[k]).c_str());

  fprintf(fp,"  </%s>\n",type);
  fprintf(fp,"</VTKFile>\n");

  int err = ferror(fp);
  if (fclose(fp) || err) return 1;
  return 0;
}
