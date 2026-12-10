#!/usr/bin/env python

# Copied from:
# https://github.com/lammps/lammps-testing/blob/ce8df751e1e39fd933991fa7d258336cb45cf32c/lammps_testing/regression.py

#   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
#   http://lammps.sandia.gov, Sandia National Laboratories
#   Steve Plimpton, sjplimp@gmail.com

#   Copyright (2003) Sandia Corporation.  Under the terms of Contract
#   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
#   certain rights in this software.  This software is distributed under
#   the GNU General Public License.

#   See the README file in the top-level LAMMPS directory.


#regression.py

#Tool for numerical comparisions of benchmark log files
#Created by Stan Moore (SNL), email: stamoor at sandia.gov
#based on benchmark.py created by Reese Jones (SNL)
#Requires log.py from Pizza.py toolkit, http://pizza.sandia.gov/


#SYNTAX: regression.py <descriptor> <LAMMPS_args> <test_dirs> <options>
#
#    descriptor = any string without spaces, appended to log files, allows multiple tests in the same directory
#    LAMMPS_args = string to launch the benchmark calculation
#      the path to the executable must be an absolute path
#      e.g. ~/lammps/src/lmp_g++ or "mpirun -np 4 ~/lammps/src/lmp_g++ -v x 10"
#    test_dirs = list of one or more dirs to recursively search for scripts
#      scripts = any in.* file
#    options = one or more keyword/value pairs
#      wildcards are expanded by Python, not the shell, so it may be necessary to escape * as \*
#
#"Gold standard" logfiles (log.gold.<descriptor>.<test>, or exactly one
#  log.<date>.<descriptor>.<test>) are automatically generated if they don't exist:
#  the test then runs once, its log becomes the gold standard, and it passes
#  if that run is clean (a warning notes that nothing was compared)


#EXAMPLES:

#python regression.py mpi_16 "mpiexec -np 16 ~/lammps/src/lmp_mpi" ~/regression/examples -only colloid 2>&1 |tee test_mpi_16.out
#python regression.py kk_gpu_2 "mpiexec -np 2 .lmp_kokkos_cuda_openmpi -k on g 2 -sf kk -pk kokkos comm/forward device comm/exchange device newton on neigh half" ~/lammps/examples -error_norm L1 -relative_error True -tolerance 0.05 -min-same-rows 2 -exclude hugoniostat nb3b colloid indent snap peri dreiding ASPHERE pour streitz srd min balance USER/cg-cmm/sds-monolayer USER/gauss-diel USER/awpmd/H USER/fep USER/misc/basal USER/lb USER/eff USER/drude USER/qtb/alpha_quartz_qbmsst USER/tally ELASTIC ellipse body dipole comb kim rigid VISCOSITY micelle USER/gle USER/qtb/methane_qbmsst USER/qtb/methane_qtb USER/cg-cmm/peg-verlet USER/pimd/para-h2 reax voronoi USER/qtb/alpha_quartz_qtb MC meam shear USER/dpd 2>&1 |tee test_kk_gpu_2_half.out


#OPTIONS:
#      -exclude <subdir1 subdir2* ...>
#        do not run tests from these sub-dirs or their children
#        default = none
#      -only <subdir1 subdir2* ...>
#        only run tests from these sub-dirs or their children
#        default = none
#      -customonly <file1 file2* ...>
#        only run tests from sub-dirs that contain these files
#        default = none
#      -custom <file_prefix>
#        read options from this file_prefix plus test name in each sub-dir, if it exists
#        valid options are: launch, descriptors, tolerance, error_norm, relative_error,
#          run_only, run_only_tolerance, run_only_columns, run_only_ignore_warnings
#        use a different prefix per harness pass (e.g. -custom options_kk) so
#          settings meant for one build, like run_only, do not reach another
#        the number of launches and descriptors must match
#        lines in file have syntax like:
#          descriptors = ["1","4","8"]
#          error_norm = "L1"
#        default = "options"
#      -error_norm <"L1" or "L2" or "max">
#        metric for comparing a column of output to gold standard answer
#        these are vector norms, treating the column as a vector
#        default = "max"
#      -relative_error <"True" or "False">
#        treat tolerance as a relative error or not
#        default = "False"
#      -tolerance <float>
#        column difference > tolerance = fail, else success
#        default = 1.0e-7
#      -logread <dir module>
#        path for where to find the log-file reading Python module
#        default = . log (log.py in this dir or somewhere Python can find it)
#      -timeout <seconds>
#        stop a test run after this many seconds and count it as failed, so
#        one hung test cannot stall the whole run (it runs in its own process
#        group, which is killed)
#        default = 0 (no limit)
#      -rebless <"True" or "False">
#        replace the gold standard of every test that runs cleanly but fails
#        its comparison with the log of this run; the gold standard keeps its
#        file name.  Tests that pass, or whose run errors out, are untouched
#        default = "False"
#      -rerun-failed <file>
#        run only the tests listed as failed in this earlier regression.py
#        output
#        default = none
#      -rebless-failed <file>
#        same as -rerun-failed <file> -rebless True: rerun the tests that
#        failed in that output and rebless the ones that still fail
#        default = none
#      -run-only <test1 test2* ...>
#        run these tests (names as in in.<name>, wildcards allowed) in
#        run-only mode: they must finish without errors, keep the gold
#        standard's stats columns and Step values, produce only finite
#        numbers and no warning that the gold standard does not have, and
#        keep the run average of each run_only_columns column within
#        run_only_tolerance (relative) of the gold standard; warnings that
#        depend on the trajectory are allowed (run_only_ignore_warnings in
#        an options file adds more); other values
#        are not compared.  Meant for stochastic tests whose trajectory
#        legitimately differs from the gold standard, e.g. a threaded
#        KOKKOS build.  An options file can also set run_only = True
#        default = none
#      -run-only-file <file>
#        run the tests listed in this file in run-only mode, one per line:
#        <dir>/<name> (dir relative to test_dirs) or <name>, wildcards
#        allowed, then optionally a run_only_tolerance for that test, or "-"
#        for structural checks only; "#" starts a comment.  Pass it only for
#        the build it is meant for, e.g. the KOKKOS pass
#        default = none
#      -run-only-tolerance <float>
#        default relative tolerance for the run_only_columns check
#        default = 0.10
#      -run-only-columns <col1 col2 ...>
#        default stats columns checked against run_only_tolerance; the
#        default Np is skipped for a test that does not print it, a column
#        named here or in an options file must be printed
#        default = Np
#

usage = """
  regression.py: numerical comparisions of logs and corresponding benchmarks
  Syntax: regression.py <descriptor> <LAMMPS_args> <test_dirs> <options>
    descriptor = any string without spaces, appended to log files
    LAMMPS_args = string to launch the benchmark calculation
      the path to the executable must be an absolute path
      e.g. ~/lammps/src/lmp_g++ or "mpirun -np 4 ~/lammps/src/lmp_g++ -v x 10"
    test_dirs = list of one or more dirs to recursively search for scripts
      scripts = any in.* file
    options = one or more keyword/value pairs
      wildcards are expanded by Python, not the shell, so it may be necessary to escape * as \\*
      -exclude <subdir1 subdir2* ...>
        do not run tests from these sub-dirs or their children
        default = none
      -only <subdir1 subdir2* ...>
        only run tests from these sub-dirs or their children
        default = none
      -customonly <file1 file2* ...>
        only run tests from sub-dirs that contain these files
        default = none
      -customtest in.test
        only run a single test with this "in" file
      -custom <file_prefix>
        read options from this file_prefix plus test name in each sub-dir, if it exists
        valid options are: launch, descriptors, tolerance, error_norm, relative_error,
          run_only, run_only_tolerance, run_only_columns, run_only_ignore_warnings
        use a different prefix per harness pass (e.g. -custom options_kk) so
          settings meant for one build, like run_only, do not reach another
        the number of launches and descriptors must match
        lines in file have syntax like:
          descriptors = ["1","4","8"]
          error_norm = "L1"
        default = "options"
      -error_norm <"L1" or "L2" or "max">
        metric for comparing a column of output to gold standard answer
        these are vector norms, treating the column as a vector
        default = "max"
      -relative_error <"True" or "False">
        treat tolerance as a relative error or not
        default = "False"
      -tolerance <float>
        column difference > tolerance = fail, else success
        default = 1.0e-7
      -logread <dir module>
        path for where to find the log-file reading Python module
        default = . log (log.py in this dir or somewhere Python can find it)
      -timeout <seconds>
        stop a test run after this many seconds and count it as failed, so
        one hung test cannot stall the whole run (it runs in its own process
        group, which is killed)
        default = 0 (no limit)
      -rebless <"True" or "False">
        replace the gold standard of every test that runs cleanly but fails
        its comparison with the log of this run; the gold standard keeps its
        file name.  Tests that pass, or whose run errors out, are untouched
        default = "False"
      -rerun-failed <file>
        run only the tests listed as failed in this earlier regression.py
        output
        default = none
      -rebless-failed <file>
        same as -rerun-failed <file> -rebless True: rerun the tests that
        failed in that output and rebless the ones that still fail
        default = none
      -run-only <test1 test2* ...>
        run these tests (in.<name> names, wildcards allowed) in run-only mode:
        no errors, same stats columns and Step values as the gold standard,
        finite values, no new kind of warning (except known stochastic
        ones, see run_only_ignore_warnings), and the run average of each
        run_only_columns column within run_only_tolerance (relative) of the
        gold standard; nothing else is compared.  For stochastic tests whose
        trajectory legitimately differs, e.g. threaded KOKKOS builds.
        An options file can also set run_only = True
        default = none
      -run-only-file <file>
        run the tests listed in this file in run-only mode, one per line:
        <dir>/<name> (dir relative to test_dirs) or <name>, wildcards
        allowed, then optionally a run_only_tolerance for that test, or "-"
        for structural checks only; "#" starts a comment
        default = none
      -run-only-tolerance <float>
        default relative tolerance for the run_only_columns check
        default = 0.10
      -run-only-columns <col1 col2 ...>
        default stats columns checked against run_only_tolerance; the
        default Np is skipped for a test that does not print it, a column
        named here or in an options file must be printed
        default = Np
"""

import sys
import os
import math
import re
import subprocess
import signal
import ast
from operator import itemgetter
from glob import glob
from fnmatch import fnmatchcase
import time

import shutil
import platform

#====================================================
### global variables
#====================================================
nrows = 0
not_same_rows = set()
auto_rebless_flag = False
min_same_rows = -1
custom_file = "options"
default_error_norm = "max"
default_relative_error = False
default_tolerance = 1.e-7
logread = [".","log"]
test_timeout = 0           # seconds per test run, 0 = no limit
rebless_flag = False       # -rebless: replace failing gold standards
rerun_failed = None        # -rerun-failed: [dir,test] pairs from an earlier run
run_only_patterns = []
run_only_entries = []      # [pattern, tolerance or None or "-"] from -run-only-file
run_only_used = set()      # entries that matched a test
default_run_only_tolerance = 0.10
default_run_only_columns = ["Np"]
default_run_only_columns_explicit = False
# warnings a run-only test may print although its gold standard does not:
#   whether they appear depends on the random trajectory, or they were added
#   to SPARTA after many gold standard logs were blessed and the row by row
#   comparison never looks at warnings.  options files can add more through
#   run_only_ignore_warnings (substrings of the warning text)
default_run_only_ignore_warnings = [
  "Created unexpected",
  "Summed TCE reaction probability exceeded",
  "TCE reaction(s) have a temperature exponent below",
]

#====================================================
### constants
#====================================================
fail_pattern = re.compile("FAIL");
warn_pattern = re.compile("WARNING");

#====================================================
### date
#====================================================
def date():
 return time.asctime()

#====================================================
### timer
#====================================================
def start():
  global dt
  dt = -(time.time())
def stop():
  global dt
  dt += (time.time())
  return dt

#====================================================
### run SPARTA once, with an optional time limit
#====================================================
# returns "" or a message if the run had to be killed.  the command runs in
#   its own process group so a timeout kills mpiexec and every local rank,
#   not just the shell
def run_command(lmps,input,log,stdout):
  cmd = lmps+" -in "+input+" -log "+log+" >& "+stdout
  proc = subprocess.Popen([cmd], shell=True, executable="/bin/bash",
                          start_new_session=True)
  try:
    proc.wait(timeout=(test_timeout if test_timeout > 0 else None))
    return ""
  except subprocess.TimeoutExpired:
    for sig in (signal.SIGTERM, signal.SIGKILL):
      try:
        os.killpg(proc.pid, sig)
      except ProcessLookupError:
        break
      try:
        proc.wait(timeout=10)
        break
      except subprocess.TimeoutExpired:
        continue
    return "!!! timed out after "+str(test_timeout)+" s\n"

#====================================================
### find the gold standard of a test
#====================================================
# returns [ref,msg]: ref = file name or None, msg = why there is none.
#   log.gold.<descriptor>.<test> is the stable name; otherwise exactly one
#   log.<anything>.<descriptor>.<test> is accepted, ignoring log.archive.*
#   copies (used only when nothing else exists, newest first), because
#   which of several files glob returns first is not defined
def find_gold(descriptor,test):
  stable = "log.gold."+descriptor+"."+test
  if os.path.isfile(stable): return [stable,""]
  candidates = sorted(glob("log.*."+descriptor+"."+test))
  dated = [c for c in candidates if not c.startswith("log.archive.")]
  if len(dated) == 1: return [dated[0],""]
  if len(dated) > 1:
    return [None,"!!! more than one gold standard: "+" ".join(dated)+"\n"]
  archive = [c for c in candidates if c.startswith("log.archive.")]
  if len(archive) > 0: return [max(archive,key=os.path.getmtime),""]
  return [None,""]

#====================================================
### replace a gold standard with the log of this run
#====================================================
# the gold standard keeps its file name, so in a repository a rebless is a
#   change to that file's contents, not a new file
def rebless(test,log,ref,why):
  shutil.copyfile(log,ref)
  return "WARNING: gold standard "+ref+" for test "+test+" "+why+"\n"

#====================================================
### run a regression test
#====================================================
def run_test(test,lmps,descriptor):
  global not_same_rows
  global nrows
  msg = ""
  input = "in."+test
  log = "log."+descriptor+"."+test
  stdout = "stdout."+descriptor+"."+test

  # print test header
  print("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~")
  print("dir =",os.getcwd())
  print("test =",test)
  sys.stdout.flush()
  if (custom_flag):
    print("descriptor =",descriptor)
    print("norm =",error_norm)
    print("tolerance =",tolerance)
    print("relative error =",relative_error)
    sys.stdout.flush()

  # find the gold standard; if there is none, create it
  [ref,gmsg] = find_gold(descriptor,test)
  if (gmsg != ""):
    return msg + gmsg + "!!! test "+test+" FAILED\n"
  if (ref != None):
    print("gold standard =",ref)
    sys.stdout.flush()
  else:
    # no gold standard: run the test once and keep that log as the gold
    #   standard.  running it a second time to compare against the first
    #   would double the time and, for a deterministic build, compare a run
    #   with itself, so the test passes if this run is clean
    msg += add_test(test,lmps,descriptor)
    if (fail_pattern.search(msg)):
      return msg
    ref = "log.gold."+descriptor+"."+test
    [passing,bdict,bdata,emsg] = extract_data(log,stdout)
    msg += emsg
    if (not passing):
      return msg + "!!! test "+test+" FAILED\n"
    shutil.copyfile(log,ref)
    msg += "WARNING: no gold standard for test "+test+": generated "+ref+ \
           " from this run, nothing compared\n"
    msg += "*** test "+test+" passed\n"
    return msg

  # compare current run to gold standard
  msg += "==== comparing "+log+" with "+ref+" ====\n"
  # remove old log and stdout files
  if (os.path.isfile(log)): os.remove(log)
  if (os.path.isfile(stdout)): os.remove(stdout)
  # run the test
  tmsg = run_command(lmps,input,log,stdout)
  if (tmsg != ""):
    return msg + tmsg + "!!! test "+test+" FAILED\n"
  # check if a log file was generated
  if (not os.path.isfile(log)) :
    msg += "!!! no "+log+"\n";
    msg += "!!! test "+test+" FAILED\n"
    return msg
  # extract data; a broken current log and a broken gold standard are both
  #   reported, the first must not be overwritten by the second
  [cpassing,cdict,cdata,cmsg] = extract_data(log,stdout);
  [bpassing,bdict,bdata,bmsg] = extract_data(ref,None);
  if (cmsg != ""): msg += log+": "+cmsg
  if (bmsg != ""): msg += ref+": "+bmsg
  if (cpassing and not bpassing and rebless_flag):
    return msg + rebless(test,log,ref,"reblessed") + \
      "*** test "+test+" passed (reblessed)\n"
  fail = False
  if (not cpassing or not bpassing) : fail = True
  if (fail) :
    msg += "!!! test "+test+" FAILED\n"
    return msg
  if (run_only):
    rmsg = run_only_check(test,log,ref,cdict,cdata,bdict,bdata)
    if (fail_pattern.search(rmsg) and rebless_flag):
      return msg + rmsg.replace("FAILED","failed the run-only check") + \
        rebless(test,log,ref,"reblessed") + "*** test "+test+" passed (reblessed)\n"
    if (not fail_pattern.search(rmsg) and auto_rebless_flag):
      rmsg += rebless(test,log,ref,"has been auto-reblessed")
    return msg + rmsg

  # compare columns
  not_same_rows.clear()
  cols = list(range(len(bdict)))
  if (len(cdata) != len(bdata)):
    msg += "!!! data size "+str(len(cdata))+" does not match data "+str(len(bdata))+" in "+ref+"\n";
    if (rebless_flag):
      return msg + rebless(test,log,ref,"reblessed") + \
        "*** test "+test+" passed (reblessed)\n"
    msg += "!!! test "+test+" FAILED\n"
    return msg
  i = 0
  for name in bdict:
    [passing,cmsg] = compare(name,cdata[cols[i]],bdata[cols[i]]);
    i += 1
    msg += cmsg
    if (not passing) : fail = True

  # print out results
  nsame_rows = nrows - len(not_same_rows)
  if (not fail):
    if (nrows == nsame_rows):
      msg += "\nAll rows are identical\n"
    else:
      msg += "\nWARNING: Only "+str(nsame_rows)+" out of "+str(nrows)+" rows are identical\n"
    if (auto_rebless_flag):
      dmy = time.strftime("%d%b%y")
      hms = time.strftime("%H:%M:%S")
      shutil.copyfile(ref,"old_"+ref+"_"+dmy+"_"+hms)
      shutil.copyfile(log,ref)
      msg += "WARNING: Gold standard for test "+test+" has been auto-reblessed\n"
  if (fail and rebless_flag) :
    msg += rebless(test,log,ref,"reblessed")
    msg += "*** test "+test+" passed (reblessed)\n"
  elif (fail) :
    msg += "!!! test "+test+" FAILED\n"
  else :
    msg += "*** test "+test+" passed\n"
  return msg

#====================================================
### add a regression test
#====================================================
def add_test(test,lmps,descriptor):
  input = "in."+test;
  log = "log."+descriptor+"."+test
  stdout = "stdout."+descriptor+"."+test
  msg = "==== generating gold standard for test "+test+" ====\n"
  if (os.path.isfile(log)): os.remove(log)
  if (os.path.isfile(stdout)): os.remove(stdout)
  tmsg = run_command(lmps,input,log,stdout)
  if (tmsg != ""):
    return msg + tmsg + "!!! test "+test+" FAILED\n"
  if (not os.path.isfile(log)) :
    msg += "!!! no "+log+"\n";
    msg += "!!! test "+test+" FAILED\n"
    return msg
  return msg

#====================================================
### extract data from log file
#====================================================
def extract_data(file,stdout):
  msg = ""
  dictionary = [];
  data = []
  read = False

  msg = error_check(file,stdout)
  if (msg != ""):
    return [False,dictionary,data,msg]

  try:
    if logreader.__name__ == "log": lg= logreader(file)
    elif logreader.__name__ == "olog": lg= logreader(file,"Step")
    else: raise Exception("Unknown log reader")
  except:
    msg += "Invalid logfile found\n"
    return [False,dictionary,data,msg]

  if (len(lg.names) <= 0):
    msg += "Invalid logfile found\n"
    return [False,dictionary,data,msg]
  if (lg.nlen <= 0):
    msg += "Invalid logfile found: no stats rows\n"
    return [False,dictionary,data,msg]

  # a malformed log (e.g. stats rows of different lengths) must fail this
  #   test, not stop the whole regression run
  try:
    for name in lg.names:
      if (name == "CPU"): continue
      dictionary.append(name)
      data.append(lg.get(name))
  except Exception:
    msg += "Invalid logfile found\n"
    return [False,dictionary,data,msg]
  return [True,dictionary,data,msg]

#====================================================
### check log and stdout file for errors
#====================================================
def error_check(file,stdout):
  msg = ""
  # errors="replace": a byte that is not valid UTF-8 (from MPI, the batch
  #   system or a crashing binary) must not stop the regression run
  for name in [file,stdout]:
    if name == None: continue
    with open(name, "r", errors="replace") as text_file:
      for line in text_file:
        if "ERROR" in line or "exited on signal" in line:
          msg += line
  return msg

#====================================================
### run-only check of a stochastic test
#====================================================
# a test whose trajectory may legitimately differ from the gold standard
# (e.g. KOKKOS with several threads, where random number streams and the
# order of atomic updates depend on thread scheduling) is only required to
# run cleanly and stay physically close to the gold standard
def warning_kinds(file):
  kinds = set()
  for line in open(file, "r", errors="replace"):
    if "WARNING" not in line: continue
    line = re.sub(r"\(\S+:\d+\)\s*$", "", line.strip())   # (file.cpp:123)
    line = re.sub(r"[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?", "#", line)
    kinds.add(line)
  return kinds

def run_only_check(test,log,ref,cdict,cdata,bdict,bdata):
  msg = "run-only test: values are checked loosely, not compared row by row\n"
  fail = False
  if (cdict != bdict):
    msg += "!!! stats columns "+str(cdict)+" do not match "+str(bdict)+" in "+ref+"\n"
    fail = True
  else:
    cols = dict(zip(cdict,cdata))
    gold = dict(zip(bdict,bdata))
    if "Step" in cols:
      cstep = [float(v) for v in cols["Step"]]
      bstep = [float(v) for v in gold["Step"]]
      if (cstep != bstep):
        msg += "!!! Step values ("+str(len(cstep))+" rows) do not match "+ref+ \
               " ("+str(len(bstep))+" rows)\n"
        fail = True
    for name in cdict:
      if not all(math.isfinite(float(v)) for v in cols[name]):
        msg += "!!! non-finite value in column "+name+"\n"
        fail = True
    if not fail:
      for name in run_only_columns:
        if name not in cols:
          # the default column is checked only where the test prints it;
          #   a column that was asked for must be there
          if run_only_columns_explicit:
            msg += "!!! run-only column "+name+" is not in the stats output\n"
            fail = True
          else:
            msg += "run-only column "+name+" is not in the stats output, not checked\n"
          continue
        # average over the run, skipping the initial row, which is the same
        # setup in both runs and would dilute the comparison
        c = [float(v) for v in cols[name]]
        b = [float(v) for v in gold[name]]
        if len(c) > 1: c,b = c[1:],b[1:]
        cmean = sum(c)/len(c)
        bmean = sum(b)/len(b)
        if bmean == 0.0: rel = abs(cmean)
        else: rel = abs(cmean-bmean)/abs(bmean)
        msg += "{0:7s}  run average {1:.6g} vs {2:.6g}, relative difference {3:.4g}" \
               " (tolerance {4})\n".format(name,cmean,bmean,rel,run_only_tolerance)
        if rel > run_only_tolerance: fail = True
  new_kinds = warning_kinds(log) - warning_kinds(ref)
  new_kinds = [kind for kind in new_kinds
               if not any(w in kind for w in run_only_ignore_warnings)]
  for kind in sorted(new_kinds):
    msg += "!!! warning not in gold standard: "+kind+"\n"
    fail = True
  if (fail):
    msg += "!!! test "+test+" FAILED\n"
  else:
    msg += "*** test "+test+" passed (run-only)\n"
  return msg

#====================================================
### compare columns of current run and gold standard
#====================================================
def compare(name,colA,colB):
  msg = ""
  err1 = 0.
  err2 = 0.
  errmax = 0.
  norm1 = 0.
  norm2 = 0.
  normmax = 0.
  nsame_rows = 0
  global nrows
  global not_same_rows
  n = len(colB)
  nrows = n
  if (len(colA) != len(colB)):
    msg = "Cannot compare columns\n"
    return [False,msg];
  if (n == 0):
    msg = "{0:7s}  no rows to compare\n".format(name)
    return [False,msg];
  for i in range(n):
    vA = float(colA[i])
    vB = float(colB[i])
    norm1 += abs(vB)
    norm2 += vB*vB
    normmax = max(normmax,abs(vB))
    dv = vA-vB
    if (abs(dv) > tolerance):
      not_same_rows.add(i)
    else:
      nsame_rows += 1
    err1 += abs(dv)
    err2 += dv*dv
    errmax = max(errmax,abs(dv))
  norm1 /= n
  norm2 = math.sqrt(norm2/n)
  err1 /= n
  err2 = math.sqrt(err2/n)

  if error_norm == "L1":
    err = err1
    norm = norm1
  elif error_norm == "L2":
    err = err2
    norm = norm2
  elif error_norm == "max":
    err = errmax
    norm = normmax
  else:
    raise Exception("Invalid error norm")

  if (relative_error and norm > tolerance):
    err /= norm
    norm = 1.0

  if (norm > tolerance) :
    msg = "{0:7s}  error {1:4} wrt norm {2:7}\n".format(name,err,norm)
  else :
    msg = "{0:7s}           error {1:4}\n"               .format(name,err)
  pass_flag = False
  if min_same_rows >= 0:
    pass_flag = err < tolerance or nsame_rows >= min_same_rows or nsame_rows == nrows;
  else:
    pass_flag = err < tolerance
  return [pass_flag,msg];

#====================================================
### run and time tests
#====================================================
def execute(test):
  global tolerance,error_norm,relative_error,custom_flag
  global launch,descriptors
  msg = ""
  os.chdir(test[0])
  tolerance = default_tolerance
  error_norm = default_error_norm
  relative_error = default_relative_error
  launch = [default_lmps]
  descriptors = [default_descriptor]
  global run_only,run_only_tolerance,run_only_columns,run_only_ignore_warnings
  run_only = any(fnmatchcase(test[1],p) for p in run_only_patterns)
  run_only_tolerance = default_run_only_tolerance
  run_only_columns = list(default_run_only_columns)
  # -run-only-file entries name a test as <dir>/<name>, the directory relative
  #   to test_dirs or just the directory's own name (as under ctest, where
  #   test_dirs is the test's directory), or as a bare <name>.  the last
  #   matching entry applies, so specific entries can follow a wildcard
  rel = os.path.relpath(os.path.join(test[0],test[1]),home).replace(os.sep,"/")
  short = os.path.basename(os.path.normpath(test[0]))+"/"+test[1]
  for i,(pattern,tol) in enumerate(run_only_entries):
    if fnmatchcase(rel,pattern) or fnmatchcase(short,pattern) or \
       fnmatchcase(test[1],pattern):
      run_only = True
      run_only_used.add(i)
      run_only_tolerance = default_run_only_tolerance
      run_only_columns = list(default_run_only_columns)
      if tol == "-": run_only_columns = []
      elif tol is not None: run_only_tolerance = tol
  run_only_ignore_warnings = list(default_run_only_ignore_warnings)
  options = custom_file+"."+test[1]
  custom_flag = False
  # an options file may set any global; the ones that are not reset above
  #   for every test are restored after it, so they apply to this test only
  saved = {k:globals()[k] for k in ("min_same_rows","auto_rebless_flag",
           "custom_file","rebless_flag","test_timeout")}
  if os.path.isfile(os.path.join(test[0],options)):
    custom_flag = True
    exec(open(options).read(),globals())
  global run_only_columns_explicit
  run_only_columns_explicit = default_run_only_columns_explicit or \
    run_only_columns != default_run_only_columns
  for i,lmp_args in enumerate(launch):
    start()
    msg += run_test(test[1],lmp_args,descriptors[i])
    elapsed_time = stop()
    msg += "elapsed time = "+str(elapsed_time)+" s for test "+test[1]+"\n"
    msg += "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n"
  globals().update(saved)
  os.chdir(home)
  return msg

#====================================================
### read a run-only file
#====================================================
# one test per line: <dir>/<name> or <name> (wildcards allowed), then
#   optionally the relative tolerance for the run_only_columns check, or "-"
#   to check structure only (clean run, Step values, finite numbers, no new
#   warning); "#" starts a comment
def read_run_only_file(path):
  for n,line in enumerate(open(path),1):
    words = line.split("#")[0].split()
    if len(words) == 0: continue
    if len(words) > 2:
      raise Exception("Invalid line %d in run-only file %s" % (n,path))
    tol = None
    if len(words) == 2 and words[1] == "-": tol = "-"
    elif len(words) == 2:
      try: tol = float(words[1])
      except ValueError: tol = -1.0
      if not (math.isfinite(tol) and tol > 0.0):
        raise Exception("Invalid tolerance %s on line %d in run-only file %s"
                        % (words[1],n,path))
    run_only_entries.append([words[0],tol])

#====================================================
### read the failed tests from an earlier run's output
#====================================================
# the list regression.py prints after "!!! N of M tests failed", one
#   ['<dir>', '<test>'] per line; an output with no failures gives []
def read_failed_tests(path):
  failed = []
  reading = False
  found_end = False
  for line in open(path, errors="replace"):
    if re.match(r"^!!! \d+ of \d+ tests failed", line):
      reading = found_end = True
      continue
    if "*** no failures ***" in line: found_end = True
    if reading:
      if not line.startswith("['"): break
      failed.append(ast.literal_eval(line.strip()))
  if not found_end:
    raise Exception("No regression.py result found in "+path)
  return [[os.path.normpath(d),t] for d,t in failed]

#====================================================
### parse inputs
#====================================================
def init() :
  global default_descriptor, ntests, default_lmps, home
  global auto_rebless_flag, min_same_rows, custom_file
  global default_error_norm, default_relative_error, default_tolerance
  global logread
  global default_run_only_tolerance, default_run_only_columns
  global default_run_only_columns_explicit
  global test_timeout, rebless_flag, rerun_failed, narrowed

  # parse input arguments
  if (len(sys.argv) < 4):
    print(usage)
    sys.exit(1)
  default_descriptor = sys.argv[1]
  default_lmps = sys.argv[2]
  top_dir = os.path.abspath(sys.argv[3])
  launch_dir = os.getcwd()
  dirs = [name for name in os.listdir(top_dir) if os.path.isdir(os.path.join(top_dir, name))]
  tests = []
  exclude_dirs = []
  only_dirs = []
  only_files = []
  only_tests = []
  os.chdir(top_dir)
  home = os.getcwd()
  cnt = 4
  keywords = ["-auto-rebless","-min-same-rows","-exclude","-only",
              "-customonly","-customtest","-custom","-error_norm",
              "-relative_error","-tolerance","-logread",
              "-run-only","-run-only-file","-run-only-tolerance",
              "-run-only-columns","-timeout","-rebless","-rerun-failed",
              "-rebless-failed"]
  while (cnt < len(sys.argv)):
    option = sys.argv[cnt]
    if ("-auto-rebless" == option):
      flag = sys.argv[cnt+1]
      if (flag.lower() == "true"):
        auto_rebless_flag = True
      elif (flag.lower() == "false"):
        auto_rebless_flag = False
      else:
        raise Exception("Invalid optional arguements for regression.py")
      cnt += 2
    elif ("-min-same-rows" == option):
      min_same_rows = int(sys.argv[cnt+1])
      cnt += 2
    elif ("-exclude" == option):
      cnt += 1
      while sys.argv[cnt] not in keywords:
        names = [name for name in glob(os.path.join(top_dir, sys.argv[cnt])) if os.path.isdir(name)]
        if len(names) == 0:
          raise Exception("Directory " + sys.argv[cnt] + " not found")
        for name in names:
          exclude_dirs.append(name)
        cnt += 1
        if cnt == len(sys.argv): break
    elif ("-only" == option):
      cnt += 1
      while sys.argv[cnt] not in keywords:
        names = [name for name in glob(os.path.join(top_dir, sys.argv[cnt])) if os.path.isdir(name)]
        if len(names) == 0:
          raise Exception("Directory " + sys.argv[cnt] + " not found")
        for name in names:
          only_dirs.append(name)
        cnt += 1
        if cnt == len(sys.argv): break
    elif ("-customonly" == option):
      cnt += 1
      while sys.argv[cnt] not in keywords:
        only_files.append(sys.argv[cnt])
        cnt += 1
        if cnt == len(sys.argv): break
    elif ("-customtest" == option):
      cnt += 1
      only_tests.append(sys.argv[cnt])
      cnt += 1
      if cnt == len(sys.argv): break
    elif ("-custom" == option):
      custom_file = sys.argv[cnt+1]
      cnt += 2
    elif ("-error_norm" == option):
      default_error_norm = sys.argv[cnt+1]
      cnt += 2
    elif ("-relative_error" == option):
      flag = sys.argv[cnt+1]
      if (flag == "True"):
        default_relative_error = True
      elif (flag == "False"):
        default_relative_error = False
      else:
        raise Exception("Invalid optional arguements for regression.py")
      cnt += 2
    elif ("-tolerance" == option):
      default_tolerance = float(sys.argv[cnt+1])
      cnt += 2
    elif ("-logread" == option):
      logread = [os.path.abspath(sys.argv[cnt+1]),sys.argv[cnt+2]]
      cnt += 3
    elif ("-run-only" == option):
      cnt += 1
      while cnt < len(sys.argv) and sys.argv[cnt] not in keywords:
        run_only_patterns.append(sys.argv[cnt])
        cnt += 1
    elif ("-timeout" == option):
      test_timeout = float(sys.argv[cnt+1])
      cnt += 2
    elif ("-rebless" == option):
      flag = sys.argv[cnt+1].lower()
      if flag not in ("true","false"):
        raise Exception("Invalid optional arguements for regression.py")
      rebless_flag = (flag == "true")
      cnt += 2
    elif ("-rerun-failed" == option or "-rebless-failed" == option):
      rerun_failed = read_failed_tests(os.path.join(launch_dir,sys.argv[cnt+1]))
      if ("-rebless-failed" == option): rebless_flag = True
      cnt += 2
    elif ("-run-only-file" == option):
      read_run_only_file(os.path.join(launch_dir,sys.argv[cnt+1]))
      cnt += 2
    elif ("-run-only-tolerance" == option):
      default_run_only_tolerance = float(sys.argv[cnt+1])
      cnt += 2
    elif ("-run-only-columns" == option):
      cnt += 1
      default_run_only_columns = []
      default_run_only_columns_explicit = True
      while cnt < len(sys.argv) and sys.argv[cnt] not in keywords:
        default_run_only_columns.append(sys.argv[cnt])
        cnt += 1
    else:
      raise Exception("Invalid optional arguements for regression.py")

  if len(only_tests) == 0:
    # recursively loop through directories to get tests
    for x in os.walk(top_dir):
      dir = x[0];
      if ".svn" in dir: continue

      # exclude these directories
      if len(exclude_dirs) > 0:
        skip = False
        for i in exclude_dirs:
          for y in os.walk(i):
            if y[0] == dir: skip = True
        if skip: continue

      # only include these directories
      if len(only_dirs) > 0:
        skip = True
        for i in only_dirs:
          for y in os.walk(i):
            if y[0] == dir: skip = False
        if skip: continue

      # only include directories with these files
      if len(only_files) > 0:
        skip = True
        for name in only_files:
          for path in glob(os.path.join(dir,name)):
            if os.path.isfile(path):
              skip = False
        if skip: continue

      os.chdir(dir);
      for path in glob("./in.*"):
        test = path[5:];
        tests.append([dir,test])
      os.chdir(home)
    ntests = len(tests)
    #tests.sort()
  else:
    ntests = 1
    os.chdir(top_dir)
    path = glob("./"+only_tests[0])[0]
    test = os.path.basename(path)[3:]
    dir = os.path.dirname(top_dir+"/"+path)
    tests.append([dir,test])
    os.chdir(home)

  # only rerun the tests an earlier run reported as failed
  if rerun_failed != None:
    tests = [t for t in tests if [os.path.normpath(t[0]),t[1]] in rerun_failed]
    ntests = len(tests)
  narrowed = len(only_dirs) > 0 or len(only_tests) > 0 or rerun_failed != None

  # print header
  print("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~")
  print("start: ",date())
  print("ntests:",ntests)
  print("default descriptor:",default_descriptor)
  print("default norm:",default_error_norm)
  print("default tolerance:",default_tolerance)
  print("default relative error:",default_relative_error)
  if test_timeout > 0: print("timeout per test run:",test_timeout,"s")
  if rebless_flag: print("rebless: gold standards of failing tests are replaced")
  if rerun_failed != None: print("rerunning the tests that failed earlier:",len(rerun_failed))
  if len(run_only_patterns) > 0 or len(run_only_entries) > 0:
    if len(run_only_patterns) > 0:
      print("run-only tests:"," ".join(run_only_patterns))
    if len(run_only_entries) > 0:
      print("run-only file entries:",len(run_only_entries))
    print("default run-only columns:"," ".join(default_run_only_columns))
    print("default run-only tolerance:",default_run_only_tolerance)
  print("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~")
  print()
  print("subdirs =",dirs)
  print()
  sys.stdout.flush()

  return tests

#====================================================
### main
#====================================================
if __name__ == '__main__':
  tests = init()

  if logread[0] != ".": sys.path.append(logread[0])
  strcmd = "from %s import %s as logreader" % (logread[1],logread[1])
  exec(strcmd)

  nfails = 0
  fail_list = []
  nwarnings = 0
  warn_list = []
  run_only_list = []
  rebless_list = []

  # run the tests

  for test in tests:
    msg = execute(test)
    if "passed (run-only)" in msg or "run-only test:" in msg:
      run_only_list.append(test)
    if "passed (reblessed)" in msg:
      rebless_list.append(test)
    if (fail_pattern.search(msg)) :
      nfails += 1
      fail_list.append(test)
    elif (warn_pattern.search(msg)) :
      nwarnings += 1
      warn_list.append(test)
    print(msg)
    sys.stdout.flush()

  # print out results

  print("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~")
  print("end:",date())
  if (nfails == 0):
    print(ntests,"tests passed")
    print("*** no failures ***")
  else:
    print("!!!",nfails,"of",ntests,"tests failed")
    for test in fail_list:
      print(test)
  if (len(run_only_list) > 0):
    print("\nThese tests ran in run-only mode (not compared row by row)")
    for test in run_only_list:
      print(test)
  if (len(rebless_list) > 0):
    print("\nThese tests failed and their gold standards were reblessed")
    for test in rebless_list:
      print(test)
  unused = [e[0] for i,e in enumerate(run_only_entries) if i not in run_only_used]
  if (len(unused) > 0 and not narrowed):
    # e.g. a test renamed or removed in test_dirs; not a failure, since a
    #   run selected with -only or -customtest skips most entries
    print("\nRun-only file entries that matched no test:")
    for name in unused:
      print(name)
  if (nwarnings > 0):
    print("\n!!! Warnings were generated in the following tests")
    for test in warn_list:
      print(test)
  print("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~")
  sys.stdout.flush()
