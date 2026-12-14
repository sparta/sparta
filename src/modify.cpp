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
#include "string.h"
#include "modify.h"
#include "domain.h"
#include "update.h"
#include "comm.h"
#include "compute.h"
#include "fix.h"
#include "style_compute.h"
#include "style_fix.h"
#include "memory.h"
#include "error.h"

using namespace SPARTA_NS;

#define DELTA 4

// mask settings - same as in fix.cpp

#define START_OF_STEP  1
#define END_OF_STEP    2
#define POST_RUN       4

/* ---------------------------------------------------------------------- */

Modify::Modify(SPARTA *sparta) : Pointers(sparta)
{
  nfix = maxfix = 0;
  ndefine = ndefine_init = 0;
  n_start_of_step = n_end_of_step = 0;

  fix = NULL;
  fmask = NULL;

  nfix_restart_global = 0;
  id_restart_global = style_restart_global = state_restart_global = NULL;
  size_restart_global = NULL;
  used_restart_global = NULL;
  list_start_of_step = list_end_of_step = NULL;

  end_of_step_every = NULL;
  list_pergrid = NULL;
  list_update_custom = NULL;
  list_gas_react = NULL;
  list_surf_react = NULL;
  list_custom_surf_changed = NULL;
  list_timeflag = NULL;

  ncompute = maxcompute = 0;
  compute = NULL;

  // these counts are computed by list_init_fixes(), called from Modify::init(),
  //  but classes init'ed earlier in SPARTA::init() can read them first,
  //  e.g. ReadSurf calls Modify::reset_grid_count without calling Modify::init

  n_pergrid = n_update_custom = n_gas_react = n_surf_react = 0;
  n_custom_surf_changed = 0;

  // n_timeflag is set by list_init_computes(), called from Modify::init()
  // -1 means not yet set, addstep_compute() then calls addstep_compute_all()

  n_timeflag = -1;
}

/* ---------------------------------------------------------------------- */

Modify::~Modify()
{
  // delete all fixes
  // do it via delete_fix() so callbacks are also updated correctly

  while (nfix) delete_fix(fix[0]->id);
  memory->sfree(fix);
  memory->destroy(fmask);

  restart_deallocate(0);

  // delete all computes

  for (int i = 0; i < ncompute; i++) delete compute[i];
  memory->sfree(compute);

  delete [] list_start_of_step;
  delete [] list_end_of_step;

  delete [] end_of_step_every;
  delete [] list_pergrid;
  delete [] list_update_custom;
  delete [] list_gas_react;
  delete [] list_surf_react;
  delete [] list_custom_surf_changed;
  delete [] list_timeflag;
}

/* ----------------------------------------------------------------------
   initialize all fixes and computes
------------------------------------------------------------------------- */

void Modify::init()
{
  int i;

  // every ptr to a fix or compute cached elsewhere is refreshed by this
  //   init; record the definition count it is valid for, so that a run
  //   which skips the init can refuse to use the stale ptrs

  ndefine_init = ndefine;

  // create lists of fixes with masks for calling at each stage of run

  list_init(START_OF_STEP,n_start_of_step,list_start_of_step);
  list_init_end_of_step(END_OF_STEP,n_end_of_step,list_end_of_step);

  // create other lists of fixes and computes

  list_init_fixes();
  list_init_computes();

  // init each fix

  for (i = 0; i < nfix; i++) fix[i]->init();

  // init each compute
  // set invoked_scalar,vector,etc to -1 to force new run to re-compute them
  // add initial timestep to all computes that store invocation times
  //   since any of them may be invoked by initial thermo
  // do not clear out invocation times stored within a compute,
  //   b/c some may be holdovers from previous run, like for ave fixes

  for (i = 0; i < ncompute; i++) {
    compute[i]->init();
    compute[i]->set_init();
    compute[i]->invoked_scalar = -1;
    compute[i]->invoked_vector = -1;
    compute[i]->invoked_array = -1;
    compute[i]->invoked_per_particle = -1;
    compute[i]->invoked_per_grid = -1;
    compute[i]->invoked_per_surf = -1;
    compute[i]->invoked_per_tally = -1;
  }
  addstep_compute_all(update->ntimestep);
}

/* ---------------------------------------------------------------------- */

void Modify::setup()
{
  // global fix state from a restart file is only valid until the first run
  //   after the restart file is read, so discard it now
  // not done in init(), since init() is also invoked by commands such as
  //   balance_grid, adapt_grid, write_restart, or read_restart with balancing,
  //   which may come before the fixes are re-defined

  restart_deallocate(1);

  // setup each fix

  for (int i = 0; i < nfix; i++) fix[i]->setup();
}

/* ----------------------------------------------------------------------
   start-of-timestep call, only for relevant fixes
------------------------------------------------------------------------- */

void Modify::start_of_step()
{
  for (int i = 0; i < n_start_of_step; i++)
    fix[list_start_of_step[i]]->start_of_step();
}

/* ----------------------------------------------------------------------
   end-of-timestep call, only for relevant fixes
   only call fix->end_of_step() on timesteps that are multiples of nevery
------------------------------------------------------------------------- */

void Modify::end_of_step()
{
  for (int i = 0; i < n_end_of_step; i++)
    if (update->ntimestep % end_of_step_every[i] == 0)
      fix[list_end_of_step[i]]->end_of_step();
}

/* ----------------------------------------------------------------------
   post_run call
------------------------------------------------------------------------- */

void Modify::post_run()
{
  for (int i = 0; i < nfix; i++) fix[i]->post_run();

  // must reset this to its default value, since computes may be added
  // or removed between runs and with this change we will redirect any
  // calls to addstep_compute() to addstep_compute_all() instead.

  n_timeflag = -1;
}

/* ----------------------------------------------------------------------
   pack_grid_one call, only for relevant fixes
   invoked by load balancer when grid cells migrate
------------------------------------------------------------------------- */

int Modify::pack_grid_one(int icell, char *buf, int memflag)
{
  char *ptr = buf;
  for (int i = 0; i < n_pergrid; i++)
    ptr += fix[list_pergrid[i]]->pack_grid_one(icell,ptr,memflag);
  return ptr-buf;
}

/* ----------------------------------------------------------------------
   unpack_grid_one call, only for relevant fixes
   invoked by load balancer when grid cells migrate
------------------------------------------------------------------------- */

int Modify::unpack_grid_one(int icell, char *buf)
{
  char *ptr = buf;
  for (int i = 0; i < n_pergrid; i++)
    ptr += fix[list_pergrid[i]]->unpack_grid_one(icell,ptr);
  return ptr-buf;
}

/* ----------------------------------------------------------------------
   copy_grid call, only for relevant fixes
   invoked when a grod cell is removed
------------------------------------------------------------------------- */

void Modify::copy_grid_one(int icell, int jcell)
{
  for (int i = 0; i < n_pergrid; i++)
    fix[list_pergrid[i]]->copy_grid_one(icell,jcell);
}

/* ----------------------------------------------------------------------
   add_grid_one call, only for relevant fixes
   invoked by adapt_grid and fix adapt when new child cells are created
------------------------------------------------------------------------- */

void Modify::add_grid_one()
{
  for (int i = 0; i < n_pergrid; i++)
    fix[list_pergrid[i]]->add_grid_one();
}

/* ----------------------------------------------------------------------
   reset_grid call, only for relevant fixes
   invoked after all grid cell removals
------------------------------------------------------------------------- */

void Modify::reset_grid_count(int nlocal)
{
  for (int i = 0; i < n_pergrid; i++)
    fix[list_pergrid[i]]->reset_grid_count(nlocal);
}

/* ----------------------------------------------------------------------
   grid_changed call, only for relevant fixes
   invoked after per-processor list of grid cells has changed
------------------------------------------------------------------------- */

void Modify::grid_changed()
{
  for (int i = 0; i < n_pergrid; i++)
    fix[list_pergrid[i]]->grid_changed();
}

/* ----------------------------------------------------------------------
   custom_surf_changed call, only for relevant fixes
   invoked after per-surf custom values have changed
------------------------------------------------------------------------- */

void Modify::custom_surf_changed()
{
  for (int i = 0; i < n_custom_surf_changed; i++)
    fix[list_custom_surf_changed[i]]->custom_surf_changed();
}

/* ----------------------------------------------------------------------
   invoke update_custom() method, only for relevant fixes
------------------------------------------------------------------------- */

void Modify::update_custom(int index, double temp_thermal,
                           double temp_rot, double temp_vib, double *vstream)
{
  for (int i = 0; i < n_update_custom; i++)
    fix[list_update_custom[i]]->update_custom(index,temp_thermal,temp_rot,
                                              temp_vib,vstream);
}

/* ----------------------------------------------------------------------
   invoke gas_react() method, only for relevant fixes
------------------------------------------------------------------------- */

void Modify::gas_react(int index)
{
  for (int i = 0; i < n_gas_react; i++)
    fix[list_gas_react[i]]->gas_react(index);
}

/* ----------------------------------------------------------------------
   invoke surf_react() method, only for relevant fixes
------------------------------------------------------------------------- */

void Modify::surf_react(Particle::OnePart *iorig, int &i, int &j)
{
  for (int m = 0; m < n_surf_react; m++) {
    fix[list_surf_react[m]]->surf_react(iorig,i,j);
  }
}

/* ----------------------------------------------------------------------
   add a new fix or replace one with same ID
------------------------------------------------------------------------- */

void Modify::add_fix(int narg, char **arg)
{
  if (domain->box_exist == 0)
    error->all(FLERR,"Fix command before simulation box is defined");
  if (narg < 2) error->all(FLERR,"Illegal fix command");

  // if fix ID exists:
  //   set newflag = 0 so create new fix in same location in fix list
  //   error if new style does not match old style
  //     since can't replace it (all when-to-invoke ptrs would be invalid)
  //   delete old fix, but do not call update_callback(),
  //     since will replace this fix and thus other fix locs will not change
  //   set ptr to NULL in case new fix scans list of fixes,
  //     e.g. scan will occur in add_callback() if called by new fix
  // if fix ID does not exist:
  //   set newflag = 1 so create new fix
  //   extend fix and fmask lists as necessary

  int ifix,newflag;
  for (ifix = 0; ifix < nfix; ifix++)
    if (strcmp(arg[0],fix[ifix]->id) == 0) break;

  if (ifix < nfix) {
    newflag = 0;
    if (strcmp(arg[1],fix[ifix]->style) != 0)
      error->all(FLERR,"Replacing a fix, but new style != old style");
    delete fix[ifix];
    fix[ifix] = NULL;
  } else {
    newflag = 1;
    if (nfix == maxfix) {
      maxfix += DELTA;
      fix = (Fix **) memory->srealloc(fix,maxfix*sizeof(Fix *),"modify:fix");
      memory->grow(fmask,maxfix,"modify:fmask");
    }
  }

  // create the Fix

  int found = 0;
  if (sparta->suffix_enable) {
    if (sparta->suffix) {
      char estyle[256];
      snprintf(estyle,256,"%s/%s",arg[1],sparta->suffix);

      if (0) return;

#define FIX_CLASS
#define FixStyle(key,Class) \
      else if (strcmp(estyle,#key) == 0) { \
        fix[ifix] = new Class(sparta,narg,arg); \
        found = 1; \
      }
#include "style_fix.h"
#undef FixStyle
#undef FIX_CLASS
    }
  }

  if (!found) {

    if (0) return;

#define FIX_CLASS
#define FixStyle(key,Class) \
    else if (strcmp(arg[1],#key) == 0) fix[ifix] = new Class(sparta,narg,arg);
#include "style_fix.h"
#undef FixStyle
#undef FIX_CLASS

    else error->all(FLERR,"Unrecognized fix style");
  }

  // if fix ID and style match global fix state stored from a restart file,
  //   pass the state to the fix so it can reset itself
  // style is the name given in the fix command, without a suffix added by
  //   the suffix command or -sf switch, so with those, state written by a
  //   fix/kk is also restored into the base fix and vice versa

  for (int i = 0; i < nfix_restart_global; i++) {
    if (strcmp(id_restart_global[i],fix[ifix]->id) == 0 &&
        strcmp(style_restart_global[i],fix[ifix]->style) == 0) {
      fix[ifix]->restart(state_restart_global[i],size_restart_global[i]);
      used_restart_global[i] = 1;
      if (comm->me == 0) {
        if (screen)
          fprintf(screen,"Resetting global fix info from restart file:\n"
                  "  fix style: %s, fix ID: %s\n",
                  fix[ifix]->style,fix[ifix]->id);
        if (logfile)
          fprintf(logfile,"Resetting global fix info from restart file:\n"
                  "  fix style: %s, fix ID: %s\n",
                  fix[ifix]->style,fix[ifix]->id);
      }
    }
  }

  // set fix mask values and increment nfix (if new)

  fmask[ifix] = fix[ifix]->setmask();
  if (newflag) nfix++;
  ndefine++;
}

/* ----------------------------------------------------------------------
   delete a Fix from list of Fixes
------------------------------------------------------------------------- */

void Modify::delete_fix(const char *id)
{
  int ifix = find_fix(id);
  if (ifix < 0) error->all(FLERR,"Could not find fix ID to delete");
  delete fix[ifix];
  //atom->update_callback(ifix);

  // move other Fixes and fmask down in list one slot

  for (int i = ifix+1; i < nfix; i++) fix[i-1] = fix[i];
  for (int i = ifix+1; i < nfix; i++) fmask[i-1] = fmask[i];
  nfix--;
  fix[nfix] = NULL;
  ndefine++;

  // remove deleted fix from lists of fix indices and shift higher indices
  // lists may be used between runs, e.g. grid callbacks from read_surf

  list_remove_fix(ifix,n_start_of_step,list_start_of_step,NULL);
  list_remove_fix(ifix,n_end_of_step,list_end_of_step,end_of_step_every);
  list_remove_fix(ifix,n_pergrid,list_pergrid,NULL);
  list_remove_fix(ifix,n_update_custom,list_update_custom,NULL);
  list_remove_fix(ifix,n_gas_react,list_gas_react,NULL);
  list_remove_fix(ifix,n_surf_react,list_surf_react,NULL);
  list_remove_fix(ifix,n_custom_surf_changed,list_custom_surf_changed,NULL);
}

/* ----------------------------------------------------------------------
   remove fix index ifix from list of N fix indices, decrement indices > ifix
   if every is not NULL, compress it in the same way as list
------------------------------------------------------------------------- */

void Modify::list_remove_fix(int ifix, int &n, int *list, int *every)
{
  int m = 0;
  for (int i = 0; i < n; i++) {
    if (list[i] == ifix) continue;
    list[m] = list[i] > ifix ? list[i]-1 : list[i];
    if (every) every[m] = every[i];
    m++;
  }
  n = m;
}

/* ----------------------------------------------------------------------
   find a fix by ID
   return index of fix or -1 if not found
------------------------------------------------------------------------- */

int Modify::find_fix(const char *id)
{
  int ifix;
  for (ifix = 0; ifix < nfix; ifix++)
    if (strcmp(id,fix[ifix]->id) == 0) break;
  if (ifix == nfix) return -1;
  return ifix;
}

/* ----------------------------------------------------------------------
   add a new compute
------------------------------------------------------------------------- */

void Modify::add_compute(int narg, char **arg)
{
  if (narg < 2) error->all(FLERR,"Illegal compute command");

  // error check

  for (int icompute = 0; icompute < ncompute; icompute++)
    if (strcmp(arg[0],compute[icompute]->id) == 0)
      error->all(FLERR,"Reuse of compute ID");

  // extend Compute list if necessary

  if (ncompute == maxcompute) {
    maxcompute += DELTA;
    compute = (Compute **)
      memory->srealloc(compute,maxcompute*sizeof(Compute *),"modify:compute");
  }

  // create the Compute

  int found = 0;
  if (sparta->suffix_enable) {
    if (sparta->suffix) {
      char estyle[256];
      snprintf(estyle,256,"%s/%s",arg[1],sparta->suffix);

      if (0) return;

#define COMPUTE_CLASS
#define ComputeStyle(key,Class) \
      else if (strcmp(estyle,#key) == 0) { \
        compute[ncompute] = new Class(sparta,narg,arg); \
        found = 1; \
      }
#include "style_compute.h"
#undef ComputeStyle
#undef COMPUTE_CLASS
    }
  }

  if (!found) {

    if (0) return;

#define COMPUTE_CLASS
#define ComputeStyle(key,Class) \
    else if (strcmp(arg[1],#key) == 0) \
      compute[ncompute] = new Class(sparta,narg,arg);
#include "style_compute.h"
#undef ComputeStyle
#undef COMPUTE_CLASS

    else error->all(FLERR,"Unrecognized compute style");
  }

  ncompute++;
  ndefine++;

  // post_constructor() can call virtual methods in parent or child
  //   which would otherwise not yet be visible in child class

  compute[ncompute-1]->post_constructor();
}

/* ----------------------------------------------------------------------
   delete a Compute from list of Computes
------------------------------------------------------------------------- */

void Modify::delete_compute(const char *id)
{
  int icompute = find_compute(id);
  if (icompute < 0) error->all(FLERR,"Could not find compute ID to delete");
  delete compute[icompute];

  // move other Computes down in list one slot

  for (int i = icompute+1; i < ncompute; i++) compute[i-1] = compute[i];
  ncompute--;
  ndefine++;
}

/* ----------------------------------------------------------------------
   find a compute by ID
   return index of compute or -1 if not found
------------------------------------------------------------------------- */

int Modify::find_compute(const char *id)
{
  int icompute;
  for (icompute = 0; icompute < ncompute; icompute++)
    if (strcmp(id,compute[icompute]->id) == 0) break;
  if (icompute == ncompute) return -1;
  return icompute;
}

/* ----------------------------------------------------------------------
   clear invoked flag of all computes
   called everywhere that computes are used, before computes are invoked
   invoked flag used to avoid re-invoking same compute multiple times
   and to flag computes that store invocation times as having been invoked
------------------------------------------------------------------------- */

void Modify::clearstep_compute()
{
  for (int icompute = 0; icompute < ncompute; icompute++)
    compute[icompute]->invoked_flag = 0;
}

/* ----------------------------------------------------------------------
   loop over computes that store invocation times
   if its invoked flag set on this timestep, schedule next invocation
   called everywhere that computes are used, after computes are invoked
------------------------------------------------------------------------- */

void Modify::addstep_compute(bigint newstep)
{
  // if called before Modify::init() or after post_run(),
  //   n_timeflag is not valid, so defer to addstep_compute_all()

  if (n_timeflag < 0) {
    addstep_compute_all(newstep);
    return;
  }

  for (int icompute = 0; icompute < n_timeflag; icompute++)
    if (compute[list_timeflag[icompute]]->invoked_flag)
      compute[list_timeflag[icompute]]->addstep(newstep);
}

/* ----------------------------------------------------------------------
   loop over all computes
   schedule next invocation for those that store invocation times
   called when not sure what computes will be needed on newstep
   do not loop only over n_timeflag, since may not be set yet
------------------------------------------------------------------------- */

void Modify::addstep_compute_all(bigint newstep)
{
  for (int icompute = 0; icompute < ncompute; icompute++)
    if (compute[icompute]->timeflag) compute[icompute]->addstep(newstep);
}

/* ----------------------------------------------------------------------
   create list of fix indices for fixes which match mask
------------------------------------------------------------------------- */

void Modify::list_init(int mask, int &n, int *&list)
{
  delete [] list;

  n = 0;
  for (int i = 0; i < nfix; i++) if (fmask[i] & mask) n++;
  list = new int[n];

  n = 0;
  for (int i = 0; i < nfix; i++) if (fmask[i] & mask) list[n++] = i;
}

/* ----------------------------------------------------------------------
   create list of fix indices for end_of_step fixes
   also create end_of_step_every[]
------------------------------------------------------------------------- */

void Modify::list_init_end_of_step(int mask, int &n, int *&list)
{
  delete [] list;
  delete [] end_of_step_every;

  n = 0;
  for (int i = 0; i < nfix; i++) if (fmask[i] & mask) n++;
  list = new int[n];
  end_of_step_every = new int[n];

  n = 0;
  for (int i = 0; i < nfix; i++)
    if (fmask[i] & mask) {
      list[n] = i;
      end_of_step_every[n++] = fix[i]->nevery;
    }
}

/* ----------------------------------------------------------------------
   create list of indices for fixes with various attributes
------------------------------------------------------------------------- */

void Modify::list_init_fixes()
{
  delete [] list_pergrid;
  delete [] list_update_custom;
  delete [] list_gas_react;
  delete [] list_surf_react;
  delete [] list_custom_surf_changed;

  n_pergrid = n_update_custom = n_gas_react = n_surf_react = 0;
  n_custom_surf_changed = 0;

  for (int i = 0; i < nfix; i++) {
    if (fix[i]->gridmigrate) n_pergrid++;
    if (fix[i]->flag_update_custom) n_update_custom++;
    if (fix[i]->flag_gas_react) n_gas_react++;
    if (fix[i]->flag_surf_react) n_surf_react++;
    if (fix[i]->flag_custom_surf_changed) n_custom_surf_changed++;
  }

  list_pergrid = new int[n_pergrid];
  list_update_custom = new int[n_update_custom];
  list_gas_react = new int[n_gas_react];
  list_surf_react = new int[n_surf_react];
  list_custom_surf_changed = new int[n_custom_surf_changed];

  n_pergrid = n_update_custom = n_gas_react = n_surf_react = 0;
  n_custom_surf_changed = 0;

  for (int i = 0; i < nfix; i++) {
    if (fix[i]->gridmigrate) list_pergrid[n_pergrid++] = i;
    if (fix[i]->flag_update_custom) list_update_custom[n_update_custom++] = i;
    if (fix[i]->flag_gas_react) list_gas_react[n_gas_react++] = i;
    if (fix[i]->flag_surf_react) list_surf_react[n_surf_react++] = i;
    if (fix[i]->flag_custom_surf_changed)
      list_custom_surf_changed[n_custom_surf_changed++] = i;
  }
}

/* ----------------------------------------------------------------------
   create list of indices for computes which various attributes
------------------------------------------------------------------------- */

void Modify::list_init_computes()
{
  delete [] list_timeflag;

  n_timeflag = 0;
  for (int i = 0; i < ncompute; i++)
    if (compute[i]->timeflag) n_timeflag++;
  list_timeflag = new int[n_timeflag];

  n_timeflag = 0;
  for (int i = 0; i < ncompute; i++)
    if (compute[i]->timeflag) list_timeflag[n_timeflag++] = i;
}

/* ----------------------------------------------------------------------
   write global state of all fixes with restart_global set to restart file
   called by all procs, only proc 0 writes the section header
   each fix's write_restart() is called by all procs and writes its state
     on proc 0 as an int byte count N followed by N bytes
   nothing is written if no fix has global state,
     so the file is then identical to one written without this section
   return 1 if a section was written, else 0
------------------------------------------------------------------------- */

int Modify::write_restart(FILE *fp, int flag)
{
  int count = 0;
  for (int i = 0; i < nfix; i++)
    if (fix[i]->restart_global) count++;
  if (count == 0) return 0;

  int me = comm->me;

  if (me == 0) {
    fwrite(&flag,sizeof(int),1,fp);
    fwrite(&count,sizeof(int),1,fp);
  }

  int n;
  for (int i = 0; i < nfix; i++) {
    if (!fix[i]->restart_global) continue;
    if (me == 0) {
      n = strlen(fix[i]->id) + 1;
      fwrite(&n,sizeof(int),1,fp);
      fwrite(fix[i]->id,sizeof(char),n,fp);
      n = strlen(fix[i]->style) + 1;
      fwrite(&n,sizeof(int),1,fp);
      fwrite(fix[i]->style,sizeof(char),n,fp);
    }
    fix[i]->write_restart(fp);
  }

  return 1;
}

/* ----------------------------------------------------------------------
   read global fix state from restart file and store it
   called by all procs after the section flag was read, proc 0 reads
   state is passed to a fix when one with matching ID and style is defined
------------------------------------------------------------------------- */

void Modify::read_restart(FILE *fp)
{
  restart_deallocate(0);

  int n = read_restart_int(fp);
  if (n <= 0) return;

  id_restart_global = new char*[n];
  style_restart_global = new char*[n];
  state_restart_global = new char*[n];
  size_restart_global = new int[n];
  used_restart_global = new int[n];

  int nbytes;
  for (int i = 0; i < n; i++) {
    id_restart_global[i] = read_restart_chunk(fp,nbytes);
    style_restart_global[i] = read_restart_chunk(fp,nbytes);
    state_restart_global[i] = read_restart_chunk(fp,size_restart_global[i]);
    used_restart_global[i] = 0;
    nfix_restart_global = i+1;
  }
}

/* ----------------------------------------------------------------------
   proc 0 reads an int from restart file, bcast to all procs
------------------------------------------------------------------------- */

int Modify::read_restart_int(FILE *fp)
{
  int value = 0;
  if (comm->me == 0) {
    if (fread(&value,sizeof(int),1,fp) != 1)
      error->one(FLERR,"Unexpected end of restart file");
  }
  MPI_Bcast(&value,1,MPI_INT,0,world);
  return value;
}

/* ----------------------------------------------------------------------
   proc 0 reads an int byte count N and N bytes from restart file
   bcast to all procs, return them in a new char array and N in nbytes
   the array is always NUL terminated, so the fix ID and style strings are
     valid strings even if the file does not contain a terminating NUL
------------------------------------------------------------------------- */

char *Modify::read_restart_chunk(FILE *fp, int &nbytes)
{
  int n = read_restart_int(fp);
  if (n < 0 || n == MAXSMALLINT)
    error->all(FLERR,"Invalid fix info in restart file");
  char *buf = new char[n+1];
  buf[n] = '\0';
  nbytes = n;
  if (comm->me == 0 && n > 0) {
    if ((int) fread(buf,sizeof(char),n,fp) != n)
      error->one(FLERR,"Unexpected end of restart file");
  }
  if (n > 0) MPI_Bcast(buf,n,MPI_CHAR,0,world);
  return buf;
}

/* ----------------------------------------------------------------------
   delete stored global fix state from restart file
   if flag set, print which entries were not re-assigned to a fix
------------------------------------------------------------------------- */

void Modify::restart_deallocate(int flag)
{
  if (nfix_restart_global == 0) return;

  if (flag && comm->me == 0) {
    int i;
    for (i = 0; i < nfix_restart_global; i++)
      if (used_restart_global[i] == 0) break;
    if (i == nfix_restart_global) {
      if (screen)
        fprintf(screen,"All restart file global fix info was re-assigned\n");
      if (logfile)
        fprintf(logfile,"All restart file global fix info was re-assigned\n");
    } else {
      if (screen) fprintf(screen,"Unused restart file global fix info:\n");
      if (logfile) fprintf(logfile,"Unused restart file global fix info:\n");
      for (i = 0; i < nfix_restart_global; i++) {
        if (used_restart_global[i]) continue;
        if (screen) fprintf(screen,"  fix style: %s, fix ID: %s\n",
                            style_restart_global[i],id_restart_global[i]);
        if (logfile) fprintf(logfile,"  fix style: %s, fix ID: %s\n",
                             style_restart_global[i],id_restart_global[i]);
      }
    }
  }

  for (int i = 0; i < nfix_restart_global; i++) {
    delete [] id_restart_global[i];
    delete [] style_restart_global[i];
    delete [] state_restart_global[i];
  }
  delete [] id_restart_global;
  delete [] style_restart_global;
  delete [] state_restart_global;
  delete [] size_restart_global;
  delete [] used_restart_global;

  nfix_restart_global = 0;
  id_restart_global = style_restart_global = state_restart_global = NULL;
  size_restart_global = NULL;
  used_restart_global = NULL;
}

/* ----------------------------------------------------------------------
   return # of bytes of allocated memory from all fixes
------------------------------------------------------------------------- */

bigint Modify::memory_usage()
{
  bigint bytes = 0;
  for (int i = 0; i < nfix; i++) bytes += fix[i]->memory_usage();
  for (int i = 0; i < ncompute; i++) bytes += compute[i]->memory_usage();
  return bytes;
}
