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
#include "adapt_macro.h"
#include "grid_macro.h"
#include "update.h"
#include "domain.h"
#include "region.h"
#include "input.h"
#include "comm.h"
#include "grid.h"
#include "modify.h"
#include "compute.h"
#include "fix.h"
#include "write_grid.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;

enum{NONE,REFINE,COARSEN};              // also in FixAdaptMacro
enum{VALUE,VARIATION};
enum{LESS,MORE};
enum{SUM,MINIMUM,MAXIMUM};
enum{REGION_ALL,REGION_ONE,REGION_CENTER};

#define INVOKED_PER_GRID 16

// errors name the command the args came from

#define ILLEGAL error->all(FLERR,mode ? "Illegal fix adapt/macro command" : \
                           "Illegal adapt_macro command")

/* ---------------------------------------------------------------------- */

AdaptMacro::AdaptMacro(SPARTA *sparta) : Pointers(sparta)
{
  me = comm->me;
  nprocs = comm->nprocs;

  mode = 0;
  file = NULL;
  skipped = 0;
  idregion = NULL;
  region = NULL;

  macro = new MacroGrid(sparta);
  nvalue = ncriteria = 0;
  values = NULL;
  rtol = atol = NULL;
  noiseflag = 0;
  knoise = 0.0;
  frozen = NULL;
}

/* ---------------------------------------------------------------------- */

AdaptMacro::~AdaptMacro()
{
  for (int i = 0; i < nvalue; i++) macro->free_value(values[i]);
  delete [] values;
  delete [] rtol;
  delete [] atol;
  delete [] file;
  delete [] idregion;
  delete macro;
  memory->destroy(frozen);
}

/* ---------------------------------------------------------------------- */

void AdaptMacro::command(int narg, char **arg)
{
  if (!grid->exist)
    error->all(FLERR,"Cannot adapt macro grid when grid is not defined");
  if (narg < 1) ILLEGAL;

  mode = 0;
  process_args(narg,arg);
  check_args(-1);

  if (me == 0) {
    if (screen) fprintf(screen,"Adapting macro grid ...\n");
    if (logfile) fprintf(logfile,"Adapting macro grid ...\n");
  }

  MPI_Barrier(world);
  double time1 = MPI_Wtime();

  // invoke init() so computes can be invoked
  // clear invoked flags, so computes tally the current grid and particles,
  //   not tallies left from the last run or reallocated by init()

  sparta->init();
  modify->clearstep_compute();

  bigint nrefine,ncoarsen;
  adapt(nrefine,ncoarsen);
  bigint ncell = ncells(0);

  if (file && (nrefine || ncoarsen)) write_file();

  MPI_Barrier(world);
  double time2 = MPI_Wtime();

  if (me == 0) {
    const char *fmt1 = "  " BIGINT_FORMAT " macro cells refined, "
      BIGINT_FORMAT " macro cells coarsened\n";
    const char *fmt2 = "  macro grid has " BIGINT_FORMAT
      " cells, grid has " BIGINT_FORMAT " cells\n";
    if (screen) {
      fprintf(screen,fmt1,nrefine,ncoarsen);
      fprintf(screen,fmt2,ncell,grid->ncell);
      fprintf(screen,"  CPU time = %g secs\n",time2-time1);
    }
    if (logfile) {
      fprintf(logfile,fmt1,nrefine,ncoarsen);
      fprintf(logfile,fmt2,ncell,grid->ncell);
      fprintf(logfile,"  CPU time = %g secs\n",time2-time1);
    }
  }
}

/* ----------------------------------------------------------------------
   process command args for both adapt_macro and fix adapt/macro
------------------------------------------------------------------------- */

void AdaptMacro::process_args(int narg, char **arg)
{
  if (narg < 3) ILLEGAL;

  int igroup = grid->find_group(arg[0]);
  if (igroup < 0) fail(FLERR,"%s group ID %s does not exist",arg[0]);
  groupbit = grid->bitmask[igroup];

  // define action(s)

  if (strcmp(arg[1],"refine") == 0) action1 = REFINE;
  else if (strcmp(arg[1],"coarsen") == 0) action1 = COARSEN;
  else ILLEGAL;
  int iarg = 2;

  if (strcmp(arg[2],"refine") == 0) {
    action2 = REFINE;
    iarg = 3;
  } else if (strcmp(arg[2],"coarsen") == 0) {
    action2 = COARSEN;
    iarg = 3;
  } else action2 = NONE;

  if (action1 == action2) ILLEGAL;
  if (iarg >= narg) ILLEGAL;

  // values, one more than # of args is enough

  values = new MacroGrid::Value[narg];
  rtol = new double[narg];
  atol = new double[narg];

  // define style

  if (strcmp(arg[iarg],"value") == 0) {
    if (iarg+4 > narg) ILLEGAL;
    style = VALUE;
    if (!add_value(arg[iarg+1])) value_error(arg[iarg+1]);
    rvalue = input->numeric(FLERR,arg[iarg+2]);
    cvalue = input->numeric(FLERR,arg[iarg+3]);
    iarg += 4;

  } else if (strcmp(arg[iarg],"variation") == 0) {
    style = VARIATION;
    iarg++;
    while (iarg < narg) {
      if (strncmp(arg[iarg],"c_",2) && strncmp(arg[iarg],"f_",2)) {
        if (nvalue == 0 || strncmp(arg[iarg],"v_",2) == 0)
          value_error(arg[iarg]);
        break;
      }
      if (iarg+3 > narg) ILLEGAL;
      add_value(arg[iarg]);
      rtol[nvalue-1] = input->numeric(FLERR,arg[iarg+1]);
      atol[nvalue-1] = input->numeric(FLERR,arg[iarg+2]);
      if (rtol[nvalue-1] < 0.0 || atol[nvalue-1] < 0.0)
        ILLEGAL;
      iarg += 3;
    }
    if (nvalue == 0) ILLEGAL;

  } else ILLEGAL;

  ncriteria = nvalue;

  // optional args

  niterate = 1;
  minlevel = 1;
  maxlevel = 0;
  rdecide = MORE;
  cdecide = LESS;
  combine = SUM;
  region = NULL;
  delete [] idregion;
  idregion = NULL;
  delete [] file;
  file = NULL;

  while (iarg < narg) {
    if (strcmp(arg[iarg],"iterate") == 0) {
      if (iarg+2 > narg) ILLEGAL;
      niterate = input->inumeric(FLERR,arg[iarg+1]);
      if (niterate <= 0) ILLEGAL;
      iarg += 2;
    } else if (strcmp(arg[iarg],"maxlevel") == 0) {
      if (iarg+2 > narg) ILLEGAL;
      maxlevel = input->inumeric(FLERR,arg[iarg+1]);
      if (maxlevel < 0) ILLEGAL;
      iarg += 2;
    } else if (strcmp(arg[iarg],"minlevel") == 0) {
      if (iarg+2 > narg) ILLEGAL;
      minlevel = input->inumeric(FLERR,arg[iarg+1]);
      if (minlevel < 1) ILLEGAL;
      iarg += 2;
    } else if (strcmp(arg[iarg],"thresh") == 0) {
      if (iarg+3 > narg) ILLEGAL;
      if (strcmp(arg[iarg+1],"less") == 0) rdecide = LESS;
      else if (strcmp(arg[iarg+1],"more") == 0) rdecide = MORE;
      else ILLEGAL;
      if (strcmp(arg[iarg+2],"less") == 0) cdecide = LESS;
      else if (strcmp(arg[iarg+2],"more") == 0) cdecide = MORE;
      else ILLEGAL;
      iarg += 3;
    } else if (strcmp(arg[iarg],"combine") == 0) {
      if (iarg+2 > narg) ILLEGAL;
      if (strcmp(arg[iarg+1],"sum") == 0) combine = SUM;
      else if (strcmp(arg[iarg+1],"min") == 0) combine = MINIMUM;
      else if (strcmp(arg[iarg+1],"max") == 0) combine = MAXIMUM;
      else ILLEGAL;
      iarg += 2;
    } else if (strcmp(arg[iarg],"noise") == 0) {
      if (iarg+3 > narg) ILLEGAL;
      if (style != VARIATION)
        fail(FLERR,"%s noise requires style variation");
      if (noiseflag) ILLEGAL;
      if (!add_value(arg[iarg+1])) value_error(arg[iarg+1]);
      knoise = input->numeric(FLERR,arg[iarg+2]);
      if (knoise < 0.0) ILLEGAL;
      noiseflag = 1;
      iarg += 3;
    } else if (strcmp(arg[iarg],"region") == 0) {
      if (iarg+3 > narg) ILLEGAL;
      int iregion = domain->find_region(arg[iarg+1]);
      if (iregion == -1)
        fail(FLERR,"%s region ID %s does not exist",arg[iarg+1]);
      region = domain->regions[iregion];
      delete [] idregion;
      idregion = new char[strlen(arg[iarg+1])+1];
      strcpy(idregion,arg[iarg+1]);
      if (strcmp(arg[iarg+2],"all") == 0) regstyle = REGION_ALL;
      else if (strcmp(arg[iarg+2],"one") == 0) regstyle = REGION_ONE;
      else if (strcmp(arg[iarg+2],"center") == 0) regstyle = REGION_CENTER;
      else ILLEGAL;
      iarg += 3;
    } else if (strcmp(arg[iarg],"file") == 0) {
      if (iarg+2 > narg) ILLEGAL;
      file = new char[strlen(arg[iarg+1])+1];
      strcpy(file,arg[iarg+1]);
      iarg += 2;
    } else ILLEGAL;
  }

  if (maxlevel && maxlevel < minlevel)
    ILLEGAL;
}

/* ----------------------------------------------------------------------
   add a value, return 0 if arg is not c_ID or f_ID with optional [N]
------------------------------------------------------------------------- */

int AdaptMacro::add_value(char *arg)
{
  if (!macro->parse_value(arg,values[nvalue])) return 0;
  nvalue++;
  return 1;
}

/* ----------------------------------------------------------------------
   error check values for both adapt_macro and fix adapt/macro
   nevery is passed only from fix adapt/macro (mode = 1)
   fix ave/grid values must be output on the steps adaptation is done
------------------------------------------------------------------------- */

void AdaptMacro::check_args(int nevery)
{
  for (int i = 0; i < nvalue; i++) {
    macro->refresh_value(values[i]);
    if (values[i].which != MacroGrid::FIX) continue;
    Fix *fix = modify->fix[modify->find_fix(values[i].id)];
    bigint step = (mode == 0) ? update->ntimestep : nevery;
    if (step % fix->per_grid_freq)
      fail(FLERR,"%s uses fix ave/grid %s which is not computed at "
           "compatible time",values[i].id);
  }

  if (idregion) {
    int iregion = domain->find_region(idregion);
    if (iregion == -1)
      fail(FLERR,"%s region ID %s does not exist",idregion);
    region = domain->regions[iregion];
  }
}

/* ----------------------------------------------------------------------
   error with message fmt, which contains %s for the command name
     and optionally a 2nd %s for arg
------------------------------------------------------------------------- */

void AdaptMacro::fail(const char *file, int line, const char *fmt,
                      const char *arg)
{
  char str[256];
  snprintf(str,256,fmt,mode ? "Fix adapt/macro" : "Adapt_macro",arg);
  error->all(file,line,str);
}

/* ----------------------------------------------------------------------
   error for an arg which is not a value adaptation can use
------------------------------------------------------------------------- */

void AdaptMacro::value_error(const char *arg)
{
  fail(FLERR,"%s value %s is not a compute or fix value, "
       "only c_ID, c_ID[N], f_ID, f_ID[N] can be used",arg);
}

/* ----------------------------------------------------------------------
   perform all iterations of action1 and action2
   return global # of macro cells refined and coarsened
------------------------------------------------------------------------- */

void AdaptMacro::adapt(bigint &nrefine, bigint &ncoarsen)
{
  nrefine = ncoarsen = 0;
  skipped = 0;

  // fix ave/grid values need tallies of an output to compare

  // fix adapt/macro skips this adaptation with a warning,
  //   since a fix ave/grid defined between runs may output later

  for (int i = 0; i < nvalue; i++) {
    macro->refresh_value(values[i]);
    if (values[i].which != MacroGrid::FIX || values[i].nsample) continue;
    if (mode == 0)
      fail(FLERR,"%s uses fix ave/grid %s which has not produced output yet",
           values[i].id);
    if (me == 0) {
      char str[256];
      snprintf(str,256,"Fix adapt/macro skips the adaptation on step "
               BIGINT_FORMAT " since fix ave/grid %s has not produced "
               "output yet",update->ntimestep,values[i].id);
      error->warning(FLERR,str);
    }
    skipped = 1;
    return;
  }

  invoke_computes();

  // reset macro cells which do not tile, e.g. after grid adaptation
  // storage must exist on all procs before levels are set

  macro->rows(1,0,0,NULL);
  macro->create_storage();

  for (int iter = 0; iter < niterate; iter++) {
    bigint n1 = 0, n2 = 0;
    memory->destroy(frozen);
    frozen = NULL;

    int *before = NULL;
    int nglocal = grid->nlocal;
    if (action2 != NONE) {
      macro->setup();
      memory->create(before,nglocal,"adapt_macro:before");
      for (int i = 0; i < nglocal; i++) before[i] = macro->leaf_level(i);
    }

    if (action1 == REFINE) n1 = refine();
    else n1 = coarsen();
    if (action1 == REFINE) nrefine += n1;
    else ncoarsen += n1;

    if (action2 != NONE) {
      macro->setup();
      memory->create(frozen,nglocal,"adapt_macro:frozen");
      for (int i = 0; i < nglocal; i++)
        frozen[i] = (macro->leaf_level(i) != before[i]);
      memory->destroy(before);

      if (action2 == REFINE) n2 = refine();
      else n2 = coarsen();
      if (action2 == REFINE) nrefine += n2;
      else ncoarsen += n2;
    }

    memory->destroy(frozen);
    frozen = NULL;
    if (n1 == 0 && n2 == 0) break;
  }
}

/* ----------------------------------------------------------------------
   return global # of macro cells
   resetflag = 1 to first reset macro cells which do not tile,
     needed unless the macro grid was just adapted
------------------------------------------------------------------------- */

bigint AdaptMacro::ncells(int resetflag)
{
  if (resetflag) macro->rows(1,0,0,NULL);
  return macro->count_cells();
}

/* ----------------------------------------------------------------------
   return 1 if fix id is used by a value, else 0
------------------------------------------------------------------------- */

int AdaptMacro::uses_fix(const char *id)
{
  for (int i = 0; i < nvalue; i++)
    if (values[i].which == MacroGrid::FIX && strcmp(values[i].id,id) == 0)
      return 1;
  return 0;
}

/* ----------------------------------------------------------------------
   return 1 if a value uses a compute which is not a KOKKOS style, else 0
   such a compute reads the particles on the host when it is invoked
------------------------------------------------------------------------- */

int AdaptMacro::uses_host_compute()
{
  for (int i = 0; i < nvalue; i++) {
    if (values[i].which != MacroGrid::COMPUTE) continue;
    if (!modify->compute[modify->find_compute(values[i].id)]->kokkos_flag)
      return 1;
  }
  return 0;
}

/* ----------------------------------------------------------------------
   coarsen: merge the child macro cells of a parent cell into the parent
   eligible cells: no surfs, in group, not changed by action1,
     their macro cell is above minlevel
   each eligible cell is sent to the owner of the parent of its macro cell
   a parent is a candidate if its eligible cells tile it,
     i.e. all its children are macro cells with only eligible cells,
     it passes the region check, and none of its cells was created since
     the last output of a fix ave/grid value, see MacroGrid::copy_tallies()
   a candidate is only coarsened if the parent and each child have data
     of each value, cells outside the grid group of a fix ave/grid
     have no data of its values
   return global # of parent cells which became macro cells
------------------------------------------------------------------------- */

bigint AdaptMacro::coarsen()
{
  int i,j;

  macro->prepare(nvalue,values);

  Grid::ChildCell *cells = grid->cells;
  Grid::ChildInfo *cinfo = grid->cinfo;
  int nglocal = grid->nlocal;

  cellint *key,*subkey;
  int *keylevel,*clist;
  memory->create(key,nglocal,"adapt_macro:key");
  memory->create(subkey,nglocal,"adapt_macro:subkey");
  memory->create(keylevel,nglocal,"adapt_macro:keylevel");
  memory->create(clist,nglocal,"adapt_macro:clist");

  int n = 0;
  for (int icell = 0; icell < nglocal; icell++) {
    if (cells[icell].nsplit != 1 || cells[icell].nsurf) continue;
    if (!(cinfo[icell].mask & groupbit)) continue;
    if (frozen && frozen[icell]) continue;
    int mlev = macro->leaf_level(icell);
    if (mlev-1 < minlevel) continue;
    key[n] = macro->ancestor(cells[icell].id,mlev-1);
    keylevel[n] = mlev-1;
    subkey[n] = macro->ancestor(cells[icell].id,mlev);
    clist[n] = icell;
    n++;
  }

  char *rbuf;
  int nrecv = macro->exchange(n,key,keylevel,subkey,clist,groupbit,
                              nvalue,values,rbuf);

  memory->destroy(key);
  memory->destroy(subkey);
  memory->destroy(keylevel);
  memory->destroy(clist);

  // candidates and the rows of their merged parent and child macro cells

  int ncand = 0, nrows = 0;
  int *cfirst,*clast,*prow,*nchild;
  memory->create(cfirst,nrecv,"adapt_macro:cfirst");
  memory->create(clast,nrecv,"adapt_macro:clast");
  memory->create(prow,nrecv,"adapt_macro:prow");
  memory->create(nchild,nrecv,"adapt_macro:nchild");

  double lo[3],hi[3];
  int ifirst = 0;
  while (ifirst < nrecv) {
    MacroGrid::Head *h = macro->head(rbuf,ifirst);
    cellint pid = h->key;
    int plev = h->keylevel;
    int ilast = ifirst;
    uint64_t boxsum = 0;
    int nc = 0, fresh = 0;
    cellint last = 0;
    while (ilast < nrecv && macro->head(rbuf,ilast)->key == pid) {
      h = macro->head(rbuf,ilast);
      boxsum += h->boxunits;
      if (h->fresh) fresh = 1;
      if (ilast == ifirst || h->subkey != last) nc++;
      last = h->subkey;
      ilast++;
    }

    int candidate = macro->tile_check(boxsum,plev);
    if (fresh) candidate = 0;
    if (candidate && region) {
      grid->id_lohi(pid,plev,domain->boxlo,domain->boxhi,lo,hi);
      candidate = region_check(lo,hi);
    }
    if (candidate) {
      cfirst[ncand] = ifirst;
      clast[ncand] = ilast;
      prow[ncand] = nrows;
      nchild[ncand] = nc;
      nrows += nc+1;
      ncand++;
    }
    ifirst = ilast;
  }

  // sum tallies of parent and child rows, evaluate values

  int ntally = macro->ntally;
  double **tally,**out,**vol,**wt;
  memory->create(tally,nrows > 0 ? nrows : 1,ntally > 0 ? ntally : 1,
                 "adapt_macro:tally");
  memory->create(out,nrows > 0 ? nrows : 1,nvalue,"adapt_macro:out");
  memory->create(vol,nrows > 0 ? nrows : 1,nvalue,"adapt_macro:vol");
  memory->create(wt,nrows > 0 ? nrows : 1,nvalue,"adapt_macro:wt");

  // a candidate with a row without data of a value is not adapted

  int *cdata;
  memory->create(cdata,ncand > 0 ? ncand : 1,"adapt_macro:cdata");

  for (int c = 0; c < ncand; c++) {
    int r = prow[c];
    cdata[c] = macro->combine(rbuf,cfirst[c],clast[c],tally[r],vol[r],wt[r]);
    i = cfirst[c];
    while (i < clast[c]) {
      cellint sid = macro->head(rbuf,i)->subkey;
      j = i;
      while (j < clast[c] && macro->head(rbuf,j)->subkey == sid) j++;
      r++;
      if (!macro->combine(rbuf,i,j,tally[r],vol[r],wt[r])) cdata[c] = 0;
      i = j;
    }
  }

  macro->evaluate(nrows,nvalue,values,tally,vol,wt,out);

  // decide which candidates to coarsen
  // their cells get the parent level as their macro level

  int nreset = 0;
  int *rproc,*ricell,*rnew;
  memory->create(rproc,nrecv,"adapt_macro:rproc");
  memory->create(ricell,nrecv,"adapt_macro:ricell");
  memory->create(rnew,nrecv,"adapt_macro:rnew");

  bigint ncoarsen = 0;
  for (int c = 0; c < ncand; c++) {
    if (!cdata[c]) continue;
    int r = prow[c];
    int flag;
    if (style == VALUE) {
      double value = out[r+1][0];
      for (int k = 1; k < nchild[c]; k++) {
        double v = out[r+1+k][0];
        if (combine == SUM) value += v;
        else if (combine == MINIMUM) value = MIN(value,v);
        else value = MAX(value,v);
      }
      flag = decide_value(value,cvalue,cdecide);
    } else flag = decide_variation(out,r,nchild[c]);

    if (!flag) continue;
    ncoarsen++;
    for (i = cfirst[c]; i < clast[c]; i++) {
      MacroGrid::Head *h = macro->head(rbuf,i);
      rproc[nreset] = h->proc;
      ricell[nreset] = h->icell;
      rnew[nreset] = h->keylevel;
      nreset++;
    }
  }

  macro->reset_levels(nreset,rproc,ricell,rnew);

  memory->sfree(rbuf);
  memory->destroy(cfirst);
  memory->destroy(clast);
  memory->destroy(prow);
  memory->destroy(nchild);
  memory->destroy(tally);
  memory->destroy(out);
  memory->destroy(vol);
  memory->destroy(wt);
  memory->destroy(cdata);
  memory->destroy(rproc);
  memory->destroy(ricell);
  memory->destroy(rnew);

  bigint ncoarsen_all;
  MPI_Allreduce(&ncoarsen,&ncoarsen_all,1,MPI_SPARTA_BIGINT,MPI_SUM,world);
  return ncoarsen_all;
}

/* ----------------------------------------------------------------------
   refine: split a multi-cell macro cell into its children
   eligible cells: in a multi-cell macro cell, in group, not changed by
     action1, children of their macro cell are not finer than maxlevel
   each eligible cell is sent to the owner of its macro cell
   a macro cell is a candidate if its eligible cells tile it,
     it passes the region check, and none of its cells was created since
     the last output of a fix ave/grid value
   a candidate is only refined if it and each child have data of
     each value
   return global # of macro cells which were refined
------------------------------------------------------------------------- */

bigint AdaptMacro::refine()
{
  int i,j;

  macro->prepare(nvalue,values);

  Grid::ChildCell *cells = grid->cells;
  Grid::ChildInfo *cinfo = grid->cinfo;
  int nglocal = grid->nlocal;

  cellint *key,*subkey;
  int *keylevel,*clist;
  memory->create(key,nglocal,"adapt_macro:key");
  memory->create(subkey,nglocal,"adapt_macro:subkey");
  memory->create(keylevel,nglocal,"adapt_macro:keylevel");
  memory->create(clist,nglocal,"adapt_macro:clist");

  int n = 0;
  for (int icell = 0; icell < nglocal; icell++) {
    if (cells[icell].nsplit != 1 || cells[icell].nsurf) continue;
    if (!(cinfo[icell].mask & groupbit)) continue;
    if (frozen && frozen[icell]) continue;
    int mlev = macro->leaf_level(icell);
    if (mlev == cells[icell].level) continue;
    if (maxlevel && mlev+1 > maxlevel) continue;
    key[n] = macro->ancestor(cells[icell].id,mlev);
    keylevel[n] = mlev;
    subkey[n] = macro->ancestor(cells[icell].id,mlev+1);
    clist[n] = icell;
    n++;
  }

  char *rbuf;
  int nrecv = macro->exchange(n,key,keylevel,subkey,clist,groupbit,
                              nvalue,values,rbuf);

  memory->destroy(key);
  memory->destroy(subkey);
  memory->destroy(keylevel);
  memory->destroy(clist);

  // candidates and the rows of the macro cell and its children

  int ncand = 0, nrows = 0;
  int *cfirst,*clast,*prow,*nchild;
  memory->create(cfirst,nrecv,"adapt_macro:cfirst");
  memory->create(clast,nrecv,"adapt_macro:clast");
  memory->create(prow,nrecv,"adapt_macro:prow");
  memory->create(nchild,nrecv,"adapt_macro:nchild");

  double lo[3],hi[3];
  int ifirst = 0;
  while (ifirst < nrecv) {
    MacroGrid::Head *h = macro->head(rbuf,ifirst);
    cellint mid = h->key;
    int mlev = h->keylevel;
    int ilast = ifirst;
    uint64_t boxsum = 0;
    int nc = 0, fresh = 0;
    cellint last = 0;
    while (ilast < nrecv && macro->head(rbuf,ilast)->key == mid) {
      h = macro->head(rbuf,ilast);
      boxsum += h->boxunits;
      if (h->fresh) fresh = 1;
      if (ilast == ifirst || h->subkey != last) nc++;
      last = h->subkey;
      ilast++;
    }

    int candidate = macro->tile_check(boxsum,mlev);
    if (fresh) candidate = 0;
    if (candidate && region) {
      grid->id_lohi(mid,mlev,domain->boxlo,domain->boxhi,lo,hi);
      candidate = region_check(lo,hi);
    }
    if (candidate) {
      cfirst[ncand] = ifirst;
      clast[ncand] = ilast;
      prow[ncand] = nrows;
      nchild[ncand] = nc;
      nrows += nc+1;
      ncand++;
    }
    ifirst = ilast;
  }

  // sum tallies of macro cell and child rows, evaluate values

  int ntally = macro->ntally;
  double **tally,**out,**vol,**wt;
  memory->create(tally,nrows > 0 ? nrows : 1,ntally > 0 ? ntally : 1,
                 "adapt_macro:tally");
  memory->create(out,nrows > 0 ? nrows : 1,nvalue,"adapt_macro:out");
  memory->create(vol,nrows > 0 ? nrows : 1,nvalue,"adapt_macro:vol");
  memory->create(wt,nrows > 0 ? nrows : 1,nvalue,"adapt_macro:wt");

  // a candidate with a row without data of a value is not adapted

  int *cdata;
  memory->create(cdata,ncand > 0 ? ncand : 1,"adapt_macro:cdata");

  for (int c = 0; c < ncand; c++) {
    int r = prow[c];
    cdata[c] = macro->combine(rbuf,cfirst[c],clast[c],tally[r],vol[r],wt[r]);
    i = cfirst[c];
    while (i < clast[c]) {
      cellint sid = macro->head(rbuf,i)->subkey;
      j = i;
      while (j < clast[c] && macro->head(rbuf,j)->subkey == sid) j++;
      r++;
      if (!macro->combine(rbuf,i,j,tally[r],vol[r],wt[r])) cdata[c] = 0;
      i = j;
    }
  }

  macro->evaluate(nrows,nvalue,values,tally,vol,wt,out);

  // decide which candidates to refine
  // their cells get the child level as macro level,
  //   0 if the child is the cell itself

  int nreset = 0;
  int *rproc,*ricell,*rnew;
  memory->create(rproc,nrecv,"adapt_macro:rproc");
  memory->create(ricell,nrecv,"adapt_macro:ricell");
  memory->create(rnew,nrecv,"adapt_macro:rnew");

  bigint nrefine = 0;
  for (int c = 0; c < ncand; c++) {
    if (!cdata[c]) continue;
    int r = prow[c];
    int flag;
    if (style == VALUE) flag = decide_value(out[r][0],rvalue,rdecide);
    else flag = !decide_variation(out,r,nchild[c]);

    if (!flag) continue;
    nrefine++;
    for (i = cfirst[c]; i < clast[c]; i++) {
      MacroGrid::Head *h = macro->head(rbuf,i);
      int newlevel = h->keylevel + 1;
      rproc[nreset] = h->proc;
      ricell[nreset] = h->icell;
      rnew[nreset] = (newlevel < h->level) ? newlevel : 0;
      nreset++;
    }
  }

  macro->reset_levels(nreset,rproc,ricell,rnew);

  memory->sfree(rbuf);
  memory->destroy(cfirst);
  memory->destroy(clast);
  memory->destroy(prow);
  memory->destroy(nchild);
  memory->destroy(tally);
  memory->destroy(out);
  memory->destroy(vol);
  memory->destroy(wt);
  memory->destroy(cdata);
  memory->destroy(rproc);
  memory->destroy(ricell);
  memory->destroy(rnew);

  bigint nrefine_all;
  MPI_Allreduce(&nrefine,&nrefine_all,1,MPI_SPARTA_BIGINT,MPI_SUM,world);
  return nrefine_all;
}

/* ----------------------------------------------------------------------
   return 1 if value is less or more than thresh, as decide requests
------------------------------------------------------------------------- */

int AdaptMacro::decide_value(double value, double thresh, int decide)
{
  if (decide == LESS) return (value < thresh) ? 1 : 0;
  return (value > thresh) ? 1 : 0;
}

/* ----------------------------------------------------------------------
   return 1 if all nc child rows following row r agree with row r
     within tolerance for all criteria values
   tolerance = max(rtol*|parent|, atol, knoise*|child|/sqrt(N))
     N = # of particle samples in child = noise value * its # of samples
------------------------------------------------------------------------- */

int AdaptMacro::decide_variation(double **out, int r, int nc)
{
  int nsample_noise = noiseflag ? values[nvalue-1].nsample : 1;

  for (int v = 0; v < ncriteria; v++) {
    double fp = out[r][v];
    for (int k = 1; k <= nc; k++) {
      double fc = out[r+k][v];
      double tol = MAX(rtol[v]*fabs(fp),atol[v]);
      if (noiseflag) {
        double nsamples = out[r+k][nvalue-1] * nsample_noise;
        if (nsamples > 0.0) tol = MAX(tol,knoise*fabs(fc)/sqrt(nsamples));
      }
      if (fabs(fc-fp) > tol) return 0;
    }
  }
  return 1;
}

/* ----------------------------------------------------------------------
   invoke computes of compute values, so their tallies are current
------------------------------------------------------------------------- */

void AdaptMacro::invoke_computes()
{
  for (int i = 0; i < nvalue; i++) {
    if (values[i].which != MacroGrid::COMPUTE) continue;
    Compute *c = modify->compute[modify->find_compute(values[i].id)];
    if (!(c->invoked_flag & INVOKED_PER_GRID)) {
      c->compute_per_grid();
      c->invoked_flag |= INVOKED_PER_GRID;
    }
  }
}

/* ----------------------------------------------------------------------
   return 1 if box lo,hi passes the region check, as in adapt_grid
------------------------------------------------------------------------- */

int AdaptMacro::region_check(double *lo, double *hi)
{
  double pt[3];
  int dim = domain->dimension;

  if (regstyle == REGION_CENTER) {
    pt[0] = 0.5 * (lo[0] + hi[0]);
    pt[1] = 0.5 * (lo[1] + hi[1]);
    pt[2] = (dim == 3) ? 0.5 * (lo[2] + hi[2]) : 0.0;
    return region->match(pt) ? 1 : 0;
  }

  int ncorner = (dim == 3) ? 8 : 4;
  for (int i = 0; i < ncorner; i++) {
    pt[0] = (i & 1) ? hi[0] : lo[0];
    pt[1] = (i & 2) ? hi[1] : lo[1];
    pt[2] = (dim == 3) ? ((i & 4) ? hi[2] : lo[2]) : 0.0;
    int match = region->match(pt);
    if (regstyle == REGION_ALL && !match) return 0;
    if (regstyle == REGION_ONE && match) return 1;
  }
  return (regstyle == REGION_ALL) ? 1 : 0;
}

/* ----------------------------------------------------------------------
   write macro grid file, '*' in file name is replaced by the timestep
------------------------------------------------------------------------- */

void AdaptMacro::write_file()
{
  WriteGrid *wg = new WriteGrid(sparta);
  wg->silent = 1;

  char *expandfile = NULL;
  char *fname = file;
  if (strchr(file,'*')) {
    expandfile = new char[strlen(file) + 16];
    char *ptr = strchr(file,'*');
    *ptr = '\0';
    sprintf(expandfile,"%s" BIGINT_FORMAT "%s",file,update->ntimestep,ptr+1);
    *ptr = '*';
    fname = expandfile;
  }

  char yes[] = "yes";
  char macrostr[] = "macro";
  char *args[3] = {fname,macrostr,yes};
  wg->command(3,args);

  delete [] expandfile;
  delete wg;
}
