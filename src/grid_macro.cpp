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
#include "stdlib.h"
#include "string.h"
#include "math.h"
#include "grid_macro.h"
#include "grid.h"
#include "domain.h"
#include "comm.h"
#include "modify.h"
#include "compute.h"
#include "fix.h"
#include "fix_ave_grid.h"
#include "hashlittle.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;

enum{INT,DOUBLE};                 // same as Grid custom attributes

#define DELTA 1024

enum{NODATA=1,FRESH=2};           // flags returned by copy_tallies()

/* ---------------------------------------------------------------------- */

MacroGrid::MacroGrid(SPARTA *sparta) : Pointers(sparta)
{
  me = comm->me;
  nprocs = comm->nprocs;

  mlevel = NULL;
  nrow = maxrow = 0;
  ntally = 0;
  dsize = sizeof(Head);
  ninvalid = 0;

  rid = NULL;
  rlevel = rsplit = NULL;
  rlo = rhi = NULL;
  rvol = NULL;
  rvolpp = rweightpp = NULL;
  nval = 0;
  vcol = NULL;
  rtally = NULL;
  rvalue = NULL;
  nrvalue = 0;

  nreg = maxreg = 0;
  reg = NULL;
}

/* ---------------------------------------------------------------------- */

MacroGrid::~MacroGrid()
{
  memory->destroy(rid);
  memory->destroy(rlevel);
  memory->destroy(rsplit);
  memory->destroy(rlo);
  memory->destroy(rhi);
  memory->destroy(rvol);
  memory->destroy(rvolpp);
  memory->destroy(rweightpp);
  memory->destroy(rtally);
  memory->destroy(rvalue);
  delete [] vcol;

  for (int i = 0; i < nreg; i++) free_value(reg[i]);
  memory->sfree(reg);
}

/* ----------------------------------------------------------------------
   set ptr to per-cell macro levels, must be called before other methods
     since the custom vector is reallocated when the grid changes
   with KOKKOS, the host copy of the custom vectors is made current
------------------------------------------------------------------------- */

void MacroGrid::setup()
{
  int index = find_storage();
  if (index < 0) mlevel = NULL;
  else {
    grid->sync_custom_host();
    mlevel = grid->eivec[grid->ewhich[index]];
  }
}

/* ----------------------------------------------------------------------
   return index of custom vector which stores macro levels, -1 if none
------------------------------------------------------------------------- */

int MacroGrid::find_storage()
{
  int index = grid->find_custom((char *) MACRO_NAME);
  if (index < 0) return -1;
  if (grid->etype[index] != INT || grid->esize[index] != 0)
    error->all(FLERR,"Custom grid attribute " MACRO_NAME
               " is not an integer vector");
  return index;
}

/* ----------------------------------------------------------------------
   create custom vector which stores macro levels if it does not exist
   all values are 0, so every cell is its own macro cell
   must be called by all procs
------------------------------------------------------------------------- */

int MacroGrid::create_storage()
{
  int index = find_storage();
  if (index < 0) index = grid->add_custom((char *) MACRO_NAME,INT,0);
  setup();
  return index;
}

/* ----------------------------------------------------------------------
   return macro level of owned cell icell, sub cells use their split cell
   a cell with surfs is always its own macro cell
------------------------------------------------------------------------- */

int MacroGrid::leaf_level(int icell)
{
  Grid::ChildCell *cells = grid->cells;
  if (cells[icell].nsplit <= 0) icell = grid->sinfo[cells[icell].isplit].icell;

  int level = cells[icell].level;
  if (!mlevel || cells[icell].nsurf) return level;
  int m = mlevel[icell];
  if (m <= 0 || m >= level) return level;
  return m;
}

/* ----------------------------------------------------------------------
   return ID of ancestor of cell id at level, level 0 = simulation box
   IDs of cells at level use the bits of their parent level
     plus the bits for the children of a parent at that level
------------------------------------------------------------------------- */

cellint MacroGrid::ancestor(cellint id, int level)
{
  if (level == 0) return 0;
  int nbits = grid->plevels[level-1].nbits + grid->plevels[level-1].newbits;
  if (nbits >= (int) (8*sizeof(cellint))) return id;
  cellint mask = ((cellint) 1 << nbits) - 1;
  return id & mask;
}

/* ----------------------------------------------------------------------
   parse c_ID, c_ID[N], f_ID, f_ID[N] into value v
   return 0 if arg is not of that form, else 1
   v.id is allocated, caller frees it via free_value()
------------------------------------------------------------------------- */

int MacroGrid::parse_value(char *arg, Value &v)
{
  if (strncmp(arg,"c_",2) == 0) v.which = COMPUTE;
  else if (strncmp(arg,"f_",2) == 0) v.which = FIX;
  else return 0;

  int n = strlen(arg);
  char *suffix = new char[n];
  strcpy(suffix,&arg[2]);

  // the bracket must hold only a positive integer, e.g. not c_ID[2][3]

  char *ptr = strchr(suffix,'[');
  if (ptr) {
    char *end;
    long index = strtol(ptr+1,&end,10);
    if (end == ptr+1 || *end != ']' || *(end+1) != '\0' ||
        index <= 0 || index > MAXSMALLINT)
      error->all(FLERR,"Illegal macro grid value");
    v.argindex = static_cast<int> (index);
    *ptr = '\0';
  } else v.argindex = 0;

  v.id = suffix;
  init_value(v);
  refresh_value(v);
  return 1;
}

/* ---------------------------------------------------------------------- */

void MacroGrid::init_value(Value &v)
{
  v.compute = NULL;
  v.index = 0;
  v.tally = NULL;
  v.cols = NULL;
  v.ncol = 0;
  v.nsample = 1;
  v.fresh = NULL;
  v.groupbit = 0;
  v.cgroupbit = 0;
}

/* ----------------------------------------------------------------------
   find the compute or fix of value v, error check it, and set
     the compute, tallies, and tally columns used to evaluate v
   must be called before each use since tallies are reallocated
------------------------------------------------------------------------- */

void MacroGrid::refresh_value(Value &v)
{
  char str[256];

  if (v.which == COMPUTE) {
    int icompute = modify->find_compute(v.id);
    if (icompute < 0) {
      snprintf(str,256,"Could not find macro grid compute ID %s",v.id);
      error->all(FLERR,str);
    }
    Compute *c = modify->compute[icompute];
    if (c->per_grid_flag == 0) {
      snprintf(str,256,"Macro grid compute %s does not compute per-grid info",
               v.id);
      error->all(FLERR,str);
    }
    if (!c->post_process_grid_flag) {
      snprintf(str,256,"Macro grid compute %s does not post-process its "
               "tallies",v.id);
      error->all(FLERR,str);
    }
    if (v.argindex == 0 && c->size_per_grid_cols != 0) {
      snprintf(str,256,"Macro grid compute %s does not calculate "
               "per-grid vector",v.id);
      error->all(FLERR,str);
    }
    if (v.argindex > c->size_per_grid_cols) {
      snprintf(str,256,"Macro grid compute %s array is accessed "
               "out-of-range",v.id);
      error->all(FLERR,str);
    }
    v.compute = c;
    v.index = v.argindex;
    v.ncol = c->query_tally_grid(v.argindex,v.tally,v.cols);
    v.nsample = 1;
    v.fresh = NULL;
    v.groupbit = 0;
    v.cgroupbit = c->tally_groupbit;

  } else {
    int ifix = modify->find_fix(v.id);
    if (ifix < 0) {
      snprintf(str,256,"Could not find macro grid fix ID %s",v.id);
      error->all(FLERR,str);
    }
    Fix *f = modify->fix[ifix];
    FixAveGrid *fave = dynamic_cast<FixAveGrid *>(f);
    if (!fave) {
      snprintf(str,256,"Macro grid fix %s is not fix ave/grid",v.id);
      error->all(FLERR,str);
    }
    if (v.argindex == 0 && f->size_per_grid_cols != 0) {
      snprintf(str,256,"Macro grid fix %s does not calculate per-grid vector",
               v.id);
      error->all(FLERR,str);
    }
    if (v.argindex > f->size_per_grid_cols) {
      snprintf(str,256,"Macro grid fix %s array is accessed out-of-range",
               v.id);
      error->all(FLERR,str);
    }
    v.ncol = fave->
      macro_tally(v.argindex,v.compute,v.index,v.tally,v.cols,v.nsample,
                  v.fresh,v.groupbit);
    if (v.ncol == 0) {
      snprintf(str,256,"Macro grid fix ave/grid %s value is not a compute "
               "value which post-processes its tallies",v.id);
      error->all(FLERR,str);
    }
    v.cgroupbit = v.compute->tally_groupbit;
  }
}

/* ----------------------------------------------------------------------
   set value v from compute or fix id, which = COMPUTE or FIX
   argindex = 0 for vector, 1 to N for array column
------------------------------------------------------------------------- */

void MacroGrid::set_value(Value &v, const char *id, int which, int argindex)
{
  v.id = new char[strlen(id)+1];
  strcpy(v.id,id);
  v.which = which;
  v.argindex = argindex;
  init_value(v);
  refresh_value(v);
}

/* ---------------------------------------------------------------------- */

void MacroGrid::free_value(Value &v)
{
  delete [] v.id;
  v.id = NULL;
}

/* ----------------------------------------------------------------------
   register value of compute or fix id for evaluation by rows()
   which = COMPUTE or FIX, argindex = 0 for vector, 1 to N for array column
   return index of value in reg, an existing one if already registered
------------------------------------------------------------------------- */

int MacroGrid::add_value(int which, const char *id, int argindex)
{
  for (int i = 0; i < nreg; i++)
    if (reg[i].which == which && reg[i].argindex == argindex &&
        strcmp(reg[i].id,id) == 0) return i;

  if (nreg == maxreg) {
    maxreg += 8;
    reg = (Value *) memory->srealloc(reg,maxreg*sizeof(Value),"macro:reg");
  }
  set_value(reg[nreg],id,which,argindex);
  return nreg++;
}

/* ----------------------------------------------------------------------
   create one row for each macro cell which is in grid group
   a cell is in a macro cell with other cells if its macro level < its level
   else it is its own macro cell, row values are the cell's own values
   subflag = 1: split cells are replaced by their sub cells, as dump grid
   subflag = 0: split cells are a single row, as write_grid
   if no cells are merged, rows are in the same order as dump grid output
   cells of a multi-cell macro cell are sent to the proc which owns the
     macro cell, where their tallies are summed in order of cell ID, so
     the sum does not depend on how cells are assigned to procs
   a macro cell which does not tile its box is not output as one cell:
     its cells are output individually and reset to their own macro cell
     this happens if one of its cells now has surfs, e.g. after surfs
     moved, so that cell is its own macro cell
   after the rows are created, each value is evaluated for all rows
     via the compute's post_process_grid_rows()
   cells without data of a fix ave/grid value, see copy_tallies(),
     add to the flow volume of their row but not to its values
------------------------------------------------------------------------- */

void MacroGrid::rows(int groupbit, int subflag, int nvalue, Value *values)
{
  int i,m,icell,level;
  double lo[3],hi[3];

  prepare(nvalue,values);

  Grid::ChildCell *cells = grid->cells;
  Grid::ChildInfo *cinfo = grid->cinfo;
  int nglocal = grid->nlocal;

  // reallocate row arrays for this ntally and nval

  memory->destroy(rtally);
  memory->destroy(rvolpp);
  memory->destroy(rweightpp);
  rtally = NULL;
  rvolpp = rweightpp = NULL;
  nrow = maxrow = 0;
  grow_rows(DELTA);

  // cells which are their own macro cell become rows on this proc
  // cells of multi-cell macro cells are listed to send to the owner

  int nsend = 0;
  int *slist;
  memory->create(slist,nglocal,"macro:slist");

  // loop order matches dump grid and write_grid when no cells are merged
  // cells with surfs, including split and sub cells, are never merged

  for (icell = 0; icell < nglocal; icell++) {
    int nsplit = cells[icell].nsplit;
    if (nsplit <= 0 && !subflag) continue;
    if (nsplit > 1 && subflag) continue;
    level = cells[icell].level;

    if (nsplit == 1 && leaf_level(icell) < level) {
      slist[nsend++] = icell;
      continue;
    }

    if (!(cinfo[icell].mask & groupbit)) continue;
    add_row(cells[icell].id,level,nsplit <= 0 ? -nsplit+1 : 0,
            cells[icell].lo,cells[icell].hi,cinfo[icell].volume,
            cinfo[icell].volume,cinfo[icell].weight);
    copy_tallies(icell,nvalue,values,rtally[nrow-1],NULL);
  }

  // send cells of multi-cell macro cells to owner of the macro cell

  cellint *key;
  int *keylevel;
  memory->create(key,nsend,"macro:key");
  memory->create(keylevel,nsend,"macro:keylevel");
  for (i = 0; i < nsend; i++) {
    icell = slist[i];
    keylevel[i] = leaf_level(icell);
    key[i] = ancestor(cells[icell].id,keylevel[i]);
  }

  char *rbuf;
  int nrecv = exchange(nsend,key,keylevel,NULL,slist,groupbit,
                       nvalue,values,rbuf);

  memory->destroy(key);
  memory->destroy(keylevel);
  memory->destroy(slist);

  // loop over runs of cells with same macro cell
  // if they tile it, add a row for the macro cell if all are in group
  // else add a row for each cell in group and reset its macro level

  int ninvalid_me = 0;
  int nreset = 0;
  int *rproc,*ricell,*rnew;
  memory->create(rproc,nrecv,"macro:rproc");
  memory->create(ricell,nrecv,"macro:ricell");
  memory->create(rnew,nrecv,"macro:rnew");

  double *sum,*vol,*wt;
  memory->create(sum,ntally > 0 ? ntally : 1,"macro:sum");
  memory->create(vol,nval > 0 ? nval : 1,"macro:vol");
  memory->create(wt,nval > 0 ? nval : 1,"macro:wt");

  Head *h;
  int ifirst = 0;
  while (ifirst < nrecv) {
    cellint mid = head(rbuf,ifirst)->key;
    int mlev = head(rbuf,ifirst)->keylevel;
    int ilast = ifirst;
    uint64_t boxsum = 0;
    double flowsum = 0.0;
    int allin = 1;
    while (ilast < nrecv && head(rbuf,ilast)->key == mid) {
      h = head(rbuf,ilast);
      boxsum += h->boxunits;
      flowsum += h->flowvol;
      if (!h->flag) allin = 0;
      ilast++;
    }

    if (tile_check(boxsum,mlev)) {
      if (allin) {
        combine(rbuf,ifirst,ilast,sum,vol,wt);
        grid->id_lohi(mid,mlev,domain->boxlo,domain->boxhi,lo,hi);
        add_row(mid,mlev,0,lo,hi,flowsum,0.0,0.0);
        for (m = 0; m < ntally; m++) rtally[nrow-1][m] = sum[m];
        for (int v = 0; v < nval; v++) {
          rvolpp[nrow-1][v] = vol[v];
          rweightpp[nrow-1][v] = wt[v];
        }
      }
    } else {
      ninvalid_me++;
      for (i = ifirst; i < ilast; i++) {
        h = head(rbuf,i);
        rproc[nreset] = h->proc;
        ricell[nreset] = h->icell;
        rnew[nreset] = 0;
        nreset++;
        if (!h->flag) continue;
        grid->id_lohi(h->leaf,h->level,domain->boxlo,domain->boxhi,lo,hi);
        add_row(h->leaf,h->level,0,lo,hi,h->flowvol,h->flowvol,h->weight);
        rtally_from_datum(rbuf,i);
      }
    }

    ifirst = ilast;
  }

  memory->destroy(sum);
  memory->destroy(vol);
  memory->destroy(wt);
  memory->sfree(rbuf);

  // reset macro level of cells in macro cells which do not tile

  bigint bme = ninvalid_me;
  MPI_Allreduce(&bme,&ninvalid,1,MPI_SPARTA_BIGINT,MPI_SUM,world);
  if (ninvalid) {
    reset_levels(nreset,rproc,ricell,rnew);
    if (me == 0) {
      char str[128];
      snprintf(str,128,BIGINT_FORMAT " macro cells do not tile their box "
               "and are reset to their grid cells",ninvalid);
      error->warning(FLERR,str);
    }
  }

  memory->destroy(rproc);
  memory->destroy(ricell);
  memory->destroy(rnew);

  // evaluate all values for all rows

  memory->destroy(rvalue);
  rvalue = NULL;
  nrvalue = nvalue;
  if (nvalue) {
    memory->create(rvalue,nrow > 0 ? nrow : 1,nvalue,"macro:rvalue");
    evaluate(nrow,nvalue,values,rtally,rvolpp,rweightpp,rvalue);
  }
}

/* ----------------------------------------------------------------------
   return global count of macro cells, a split cell counts as one
   each cell of a multi-cell macro cell adds its fraction of the box,
     so no communication beyond an Allreduce is needed
   assumes the macro grid tiles, as after rows()
------------------------------------------------------------------------- */

bigint MacroGrid::count_cells()
{
  setup();

  Grid::ChildCell *cells = grid->cells;
  int nglocal = grid->nlocal;

  bigint nsingle = 0;
  double fraction = 0.0;

  for (int icell = 0; icell < nglocal; icell++) {
    if (cells[icell].nsplit <= 0) continue;
    int level = cells[icell].level;
    int mlev = leaf_level(icell);
    if (mlev == level) nsingle++;
    else {
      cellint mid = ancestor(cells[icell].id,mlev);
      double vol = 1.0;
      for (int d = 0; d < domain->dimension; d++)
        vol *= cells[icell].hi[d] - cells[icell].lo[d];
      fraction += vol / box_volume(mid,mlev);
    }
  }

  bigint nsingle_all;
  double fraction_all;
  MPI_Allreduce(&nsingle,&nsingle_all,1,MPI_SPARTA_BIGINT,MPI_SUM,world);
  MPI_Allreduce(&fraction,&fraction_all,1,MPI_DOUBLE,MPI_SUM,world);

  return nsingle_all + static_cast<bigint> (fraction_all + 0.5);
}

/* ----------------------------------------------------------------------
   send one datum for each of n owned cells in clist to the proc which
     owns key[i], the macro cell the datum contributes to
   datum = Head + tallies of all values
   keylevel = level of each key, subkey = optional 2nd sort key
   return # of datums received, sorted by key, subkey, cell ID
   rbuf is allocated, caller frees it via memory->sfree()
------------------------------------------------------------------------- */

int MacroGrid::exchange(int n, cellint *key, int *keylevel, cellint *subkey,
                        int *clist, int groupbit, int nvalue, Value *values,
                        char *&rbuf)
{
  Grid::ChildCell *cells = grid->cells;
  Grid::ChildInfo *cinfo = grid->cinfo;

  char *sbuf = (char *) memory->smalloc((bigint) n*dsize,"macro:sbuf");
  int *proclist;
  memory->create(proclist,n,"macro:proclist");

  for (int i = 0; i < n; i++) {
    int icell = clist[i];
    Head *h = head(sbuf,i);
    memset(h,0,sizeof(Head));
    h->key = key[i];
    h->keylevel = keylevel[i];
    h->subkey = subkey ? subkey[i] : 0;
    h->leaf = cells[icell].id;
    h->level = cells[icell].level;
    h->proc = me;
    h->icell = icell;
    h->flag = (cinfo[icell].mask & groupbit) ? 1 : 0;
    double vol = 1.0;
    for (int d = 0; d < domain->dimension; d++)
      vol *= cells[icell].hi[d] - cells[icell].lo[d];
    h->boxvol = vol;
    h->boxunits = box_units(cells[icell].level);
    h->flowvol = cinfo[icell].volume;
    h->weight = cinfo[icell].weight;
    int flags = copy_tallies(icell,nvalue,values,tallies(sbuf,i),
                             hasdata(sbuf,i));
    h->nodata = (flags & NODATA) ? 1 : 0;
    h->fresh = (flags & FRESH) ? 1 : 0;
    proclist[i] = hashlittle(&key[i],sizeof(cellint),0) % nprocs;
  }

  char *buf;
  int nrecv = comm->rendezvous(1,n,sbuf,dsize,0,proclist,NULL,
                               0,buf,0,(void *) this);

  memory->sfree(sbuf);
  memory->destroy(proclist);

  // sort received datums by key, subkey, cell ID

  char **ptrs = (char **) memory->smalloc((bigint) nrecv*sizeof(char *),
                                          "macro:ptrs");
  for (int i = 0; i < nrecv; i++) ptrs[i] = buf + (bigint) i*dsize;
  if (nrecv) qsort(ptrs,nrecv,sizeof(char *),compare_head);

  rbuf = (char *) memory->smalloc((bigint) nrecv*dsize,"macro:rbuf");
  for (int i = 0; i < nrecv; i++)
    memcpy(rbuf + (bigint) i*dsize,ptrs[i],dsize);

  memory->sfree(ptrs);
  memory->sfree(buf);

  return nrecv;
}

/* ---------------------------------------------------------------------- */

int MacroGrid::compare_head(const void *a, const void *b)
{
  const Head *ha = *((Head * const *) a);
  const Head *hb = *((Head * const *) b);
  if (ha->key < hb->key) return -1;
  if (ha->key > hb->key) return 1;
  if (ha->subkey < hb->subkey) return -1;
  if (ha->subkey > hb->subkey) return 1;
  if (ha->leaf < hb->leaf) return -1;
  if (ha->leaf > hb->leaf) return 1;
  return 0;
}

/* ---------------------------------------------------------------------- */

MacroGrid::Head *MacroGrid::head(char *buf, int i)
{
  return (Head *) (buf + (bigint) i*dsize);
}

/* ---------------------------------------------------------------------- */

double *MacroGrid::tallies(char *buf, int i)
{
  return (double *) (buf + (bigint) i*dsize + sizeof(Head));
}

/* ----------------------------------------------------------------------
   per-value flags of datum i, 1.0 if the leaf has data of the value
------------------------------------------------------------------------- */

double *MacroGrid::hasdata(char *buf, int i)
{
  return tallies(buf,i) + ntally;
}

/* ----------------------------------------------------------------------
   copy tallies of datum i of buf to the last row, which is a single leaf
------------------------------------------------------------------------- */

void MacroGrid::rtally_from_datum(char *buf, int i)
{
  double *t = tallies(buf,i);
  for (int m = 0; m < ntally; m++) rtally[nrow-1][m] = t[m];
}

/* ----------------------------------------------------------------------
   sum tallies of datums ifirst to ilast-1 of buf into sum
   for each value v, return in vol[v] the flow volume of the datums
     summed for v, and in wt[v] the fnum weight of their sum
   datums without data of a value, see copy_tallies(), are left out of
     the value's sum and volume, unless no datum has data of the value,
     then all are summed, so its values are 0.0 as for the leaves
   if all summed datums have the same weight, the tallies are summed as is
   else each datum's tallies are scaled by weight/wref where
     wref = flow-volume-weighted mean of the weights,
     so a weighted particle counts in proportion to the molecules it stands for
   return 1 if each value has data in at least one datum, else 0
------------------------------------------------------------------------- */

int MacroGrid::combine(char *buf, int ifirst, int ilast, double *sum,
                       double *vol, double *wt)
{
  int i,m;
  Head *h;

  for (m = 0; m < ntally; m++) sum[m] = 0.0;

  int alldata = 1;
  int offset = 0;
  for (int v = 0; v < nval; v++) {
    int ncol = vcol[v];

    int skipflag = 0;
    for (i = ifirst; i < ilast; i++)
      if (hasdata(buf,i)[v] != 0.0) skipflag = 1;
    if (!skipflag) alldata = 0;

    double w0 = 0.0;
    int first = 1, same = 1;
    double sumvol = 0.0, sumwvol = 0.0;
    double sumbox = 0.0, sumwbox = 0.0;

    for (i = ifirst; i < ilast; i++) {
      if (skipflag && hasdata(buf,i)[v] == 0.0) continue;
      h = head(buf,i);
      if (first) w0 = h->weight;
      first = 0;
      if (h->weight != w0) same = 0;
      sumvol += h->flowvol;
      sumwvol += h->weight * h->flowvol;
      sumbox += h->boxvol;
      sumwbox += h->weight * h->boxvol;
    }

    double wref = w0;
    if (!same) {
      if (sumvol > 0.0) wref = sumwvol / sumvol;
      else wref = sumwbox / sumbox;
    }

    for (i = ifirst; i < ilast; i++) {
      if (skipflag && hasdata(buf,i)[v] == 0.0) continue;
      double *t = tallies(buf,i) + offset;
      double scale = same ? 1.0 : head(buf,i)->weight / wref;
      for (m = 0; m < ncol; m++) sum[offset+m] += scale * t[m];
    }

    vol[v] = sumvol;
    wt[v] = wref;
    offset += ncol;
  }

  return alldata;
}

/* ----------------------------------------------------------------------
   evaluate nvalue values for n rows of summed tallies
   vol[i][v],wt[i][v] = flow volume and fnum weight of value v of row i
   out[i][v] = value v of row i
------------------------------------------------------------------------- */

void MacroGrid::evaluate(int n, int nvalue, Value *values, double **tally,
                         double **vol, double **wt, double **out)
{
  if (n == 0) return;

  double *vvol,*vwt;
  memory->create(vvol,n,"macro:vvol");
  memory->create(vwt,n,"macro:vwt");

  int offset = 0;
  for (int v = 0; v < nvalue; v++) {
    for (int i = 0; i < n; i++) {
      vvol[i] = vol[i][v];
      vwt[i] = wt[i][v];
    }
    int *emap = new int[values[v].ncol];
    for (int k = 0; k < values[v].ncol; k++) emap[k] = offset + k;
    int ns = values[v].nsample > 0 ? values[v].nsample : 1;
    values[v].compute->post_process_grid_rows(values[v].index,ns,n,tally,emap,
                                              &out[0][v],nvalue,vvol,vwt);
    delete [] emap;
    offset += values[v].ncol;
  }

  memory->destroy(vvol);
  memory->destroy(vwt);
}

/* ----------------------------------------------------------------------
   set macro level of cells, cell i is cell icell[i] owned by proc[i]
   newlevel = 0 makes the cell its own macro cell
   must be called by all procs
------------------------------------------------------------------------- */

void MacroGrid::reset_levels(int n, int *procs, int *icells, int *newlevel)
{
  create_storage();

  int *sbuf;
  memory->create(sbuf,2*n,"macro:sbuf");
  for (int i = 0; i < n; i++) {
    sbuf[2*i] = icells[i];
    sbuf[2*i+1] = newlevel[i];
  }

  char *buf;
  int nrecv = comm->rendezvous(1,n,(char *) sbuf,2*sizeof(int),0,procs,NULL,
                               0,buf,0,(void *) this);
  memory->destroy(sbuf);

  // sub cells of a split cell store the same value as the split cell

  setup();
  Grid::ChildCell *cells = grid->cells;
  Grid::SplitInfo *sinfo = grid->sinfo;

  int *rbuf = (int *) buf;
  for (int i = 0; i < nrecv; i++) {
    int icell = rbuf[2*i];
    mlevel[icell] = rbuf[2*i+1];
    if (cells[icell].nsplit > 1) {
      int *csubs = sinfo[cells[icell].isplit].csubs;
      for (int j = 0; j < cells[icell].nsplit; j++)
        mlevel[csubs[j]] = rbuf[2*i+1];
    }
  }

  memory->sfree(buf);

  // with KOKKOS, mark the host copy modified so the device copy is updated

  grid->modify_custom_host();
}

/* ----------------------------------------------------------------------
   volume of box of cell id at level, area in 2d
------------------------------------------------------------------------- */

double MacroGrid::box_volume(cellint id, int level)
{
  double lo[3],hi[3];
  grid->id_lohi(id,level,domain->boxlo,domain->boxhi,lo,hi);
  double vol = 1.0;
  for (int d = 0; d < domain->dimension; d++) vol *= hi[d] - lo[d];
  return vol;
}

/* ----------------------------------------------------------------------
   return volume of a cell box at level in cells of the finest level,
     the product of the # of child cells of each level below it
   exact, so a tiling check misses no cell, however small
   the product of all levels is < 2^64, as cell IDs store each level
------------------------------------------------------------------------- */

uint64_t MacroGrid::box_units(int level)
{
  if (level > grid->maxlevel)
    error->one(FLERR,"Macro grid cell level exceeds grid maxlevel");
  uint64_t units = 1;
  for (int ilevel = level; ilevel < grid->maxlevel; ilevel++)
    units *= static_cast<uint64_t> (grid->plevels[ilevel].nxyz);
  return units;
}

/* ----------------------------------------------------------------------
   return 1 if cells with summed box_units() sum tile their macro cell
     at level, i.e. no cell of the macro cell is missing
------------------------------------------------------------------------- */

int MacroGrid::tile_check(uint64_t sum, int level)
{
  if (sum == box_units(level)) return 1;
  return 0;
}

/* ----------------------------------------------------------------------
   prepare for exchange() and rows() with nvalue values
   refresh values, set ntally = # of tally columns of all values,
     nval = # of values, and dsize = byte size of a leaf datum,
     which is Head + tallies + one data flag per value
------------------------------------------------------------------------- */

void MacroGrid::prepare(int nvalue, Value *values)
{
  setup();
  for (int v = 0; v < nvalue; v++) refresh_value(values[v]);
  ntally = 0;
  for (int v = 0; v < nvalue; v++) ntally += values[v].ncol;
  nval = nvalue;
  delete [] vcol;
  vcol = new int[nval > 0 ? nval : 1];
  for (int v = 0; v < nvalue; v++) vcol[v] = values[v].ncol;
  dsize = sizeof(Head) + (ntally+nval)*sizeof(double);
}

/* ----------------------------------------------------------------------
   copy tallies of all values for owned cell icell into vec
   a value has no data for the cell if the cell is not in the grid group
     of its compute, which does not tally it
   a fix ave/grid value also has none if the cell is not in the fix's
     grid group or was created since the fix's last output, e.g. by
     fix adapt, so its tallies hold no samples
   its tallies are copied as 0.0, as the compute or fix outputs 0.0 for
     such a cell
   if has is not NULL, has[v] = 1.0 if the cell has data of value v, else 0.0
   return NODATA if a value has no data, | FRESH if the cell is fresh
------------------------------------------------------------------------- */

int MacroGrid::copy_tallies(int icell, int nvalue, Value *values, double *vec,
                            double *has)
{
  int flags = 0;
  int m = 0;
  for (int v = 0; v < nvalue; v++) {
    Value *val = &values[v];
    int data = 1;
    int mask = grid->cinfo[icell].mask;
    if (val->groupbit && !(mask & val->groupbit)) data = 0;
    if (val->cgroupbit && !(mask & val->cgroupbit)) data = 0;
    if (val->fresh && val->fresh[icell]) {
      data = 0;
      flags |= FRESH;
    }
    if (!data) flags |= NODATA;
    if (has) has[v] = data ? 1.0 : 0.0;
    double *t = val->tally[icell];
    int *cols = val->cols;
    for (int k = 0; k < val->ncol; k++) vec[m++] = data ? t[cols[k]] : 0.0;
  }
  return flags;
}

/* ---------------------------------------------------------------------- */

void MacroGrid::add_row(cellint id, int level, int split, double *lo,
                        double *hi, double vol, double volpp, double weight)
{
  if (nrow == maxrow) grow_rows(maxrow+DELTA);
  rid[nrow] = id;
  rlevel[nrow] = level;
  rsplit[nrow] = split;
  for (int d = 0; d < 3; d++) {
    rlo[nrow][d] = lo[d];
    rhi[nrow][d] = hi[d];
  }
  rvol[nrow] = vol;
  for (int v = 0; v < nval; v++) {
    rvolpp[nrow][v] = volpp;
    rweightpp[nrow][v] = weight;
  }
  nrow++;
}

/* ---------------------------------------------------------------------- */

void MacroGrid::grow_rows(int n)
{
  if (n <= maxrow) return;
  maxrow = n;
  memory->grow(rid,maxrow,"macro:rid");
  memory->grow(rlevel,maxrow,"macro:rlevel");
  memory->grow(rsplit,maxrow,"macro:rsplit");
  memory->grow(rlo,maxrow,3,"macro:rlo");
  memory->grow(rhi,maxrow,3,"macro:rhi");
  memory->grow(rvol,maxrow,"macro:rvol");
  memory->grow(rvolpp,maxrow,nval > 0 ? nval : 1,"macro:rvolpp");
  memory->grow(rweightpp,maxrow,nval > 0 ? nval : 1,"macro:rweightpp");
  memory->grow(rtally,maxrow,ntally > 0 ? ntally : 1,"macro:rtally");
}
