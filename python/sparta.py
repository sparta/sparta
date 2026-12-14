# ----------------------------------------------------------------------
#   SPARTA - Stochastic PArallel Rarefied-gas Time-accurate Analyzer
#   https://sparta.github.io
#   Steve Plimpton, sjplimp@gmail.com, Michael Gallis, magalli@sandia.gov
#   Sandia National Laboratories
#
#   Copyright (2012) Sandia Corporation.  Under the terms of Contract
#   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
#   certain rights in this software.  This software is distributed under
#   the GNU General Public License.
#
#   See the README file in the top-level SPARTA directory.
# -------------------------------------------------------------------------

# Python wrapper on SPARTA library via ctypes

import sys,traceback,types
from ctypes import *

class sparta:
  def __init__(self,name="",cmdargs=None):

    # load libsparta.so by default
    # if name = "g++", load libsparta_g++.so
    # the shared library extension is platform-dependent:
    #   .so on Linux, .dylib on macOS, .dll on Windows
    # try the native extension first, then fall back to the others
    # so a library built with any naming convention can still be found

    if sys.platform == "darwin": exts = [".dylib",".so"]
    elif sys.platform.startswith("win"): exts = [".dll",".so"]
    else: exts = [".so",".dylib"]

    if not name: stem = "libsparta"
    else: stem = "libsparta_%s" % name

    self.lib = None
    for ext in exts:
      try:
        self.lib = CDLL(stem + ext,RTLD_GLOBAL)
        break
      except:
        type,value,tb = sys.exc_info()
        last_exc = (type,value,tb)
    if self.lib is None:
      traceback.print_exception(*last_exc)
      raise Exception("Could not load SPARTA dynamic library")

    # create an instance of SPARTA
    # don't know how to pass an MPI communicator from PyPar
    # no_mpi call lets SPARTA use MPI_COMM_WORLD
    # cargs = array of C strings from args

    if cmdargs:
      cmdargs.insert(0,"sparta.py")
      # ctypes c_char_p requires bytes, so encode any str arguments (Python 3)
      cmdargs = [arg.encode('utf-8') if isinstance(arg,str) else arg
                 for arg in cmdargs]
      narg = len(cmdargs)
      cargs = (c_char_p*narg)(*cmdargs)
      self.spa = c_void_p()
      self.lib.sparta_open_no_mpi(narg,cargs,byref(self.spa))
    else:
      self.spa = c_void_p()
      self.lib.sparta_open_no_mpi(0,None,byref(self.spa))
      # could use just this if SPARTA lib interface supported it
      # self.spa = self.lib.sparta_open_no_mpi(0,None)

  def __del__(self):
    if getattr(self,"spa",None): self.lib.sparta_close(self.spa)

  def close(self):
    self.lib.sparta_close(self.spa)
    self.spa = None

  # raise if the last library call left an error pending
  # the library catches SPARTA errors and stores the message

  def check_error(self):
    self.lib.sparta_has_error.restype = c_int
    if self.lib.sparta_has_error(self.spa):
      buf = create_string_buffer(512)
      self.lib.sparta_get_last_error_message(self.spa,buf,512)
      raise Exception(buf.value.decode('utf-8'))

  def file(self,file):
    file = file.encode('utf-8')
    self.lib.sparta_file(self.spa,file)
    self.check_error()

  def command(self,cmd):
    cmd = cmd.encode('utf-8')
    self.lib.sparta_command(self.spa,cmd)
    self.check_error()

  def extract_global(self,name,type):
    name = name.encode('utf-8')
    if type == 0:
      self.lib.sparta_extract_global.restype = POINTER(c_int)
    elif type == 1:
      self.lib.sparta_extract_global.restype = POINTER(c_double)
    elif type == 2:
      # 64-bit integer, e.g. ntimestep (a bigint)
      self.lib.sparta_extract_global.restype = POINTER(c_int64)
    else: return None
    ptr = self.lib.sparta_extract_global(self.spa,name)
    return ptr[0]

  def extract_compute(self,id,style,type):
    id = id.encode('utf-8')
    if type == 0:
      self.lib.sparta_extract_compute.restype = POINTER(c_double)
      ptr = self.lib.sparta_extract_compute(self.spa,id,style,type)
      return ptr[0]
    if type == 1:
      self.lib.sparta_extract_compute.restype = POINTER(c_double)
      ptr = self.lib.sparta_extract_compute(self.spa,id,style,type)
      return ptr
    if type == 2:
      self.lib.sparta_extract_compute.restype = POINTER(POINTER(c_double))
      ptr = self.lib.sparta_extract_compute(self.spa,id,style,type)
      return ptr
    return None

  # free memory for 1 double or 1 vector of doubles via sparta_free()
  # for vector, must copy nlocal returned values to local c_double vector
  # memory was allocated by library interface function

  def extract_variable(self,name,type):
    name = name.encode('utf-8')

    # variable style must match the requested type, else the library
    # returns a single double where nplocal values would be read
    # SPARTA_VAR_EQUAL = 0, PARTICLE = 1, INTERNAL = 5

    self.lib.sparta_extract_variable_datatype.restype = c_int
    style = self.lib.sparta_extract_variable_datatype(self.spa,name)
    if type == 0 and style not in (0,5): return None
    if type == 1 and style != 1: return None

    if type == 0:
      self.lib.sparta_extract_variable.restype = POINTER(c_double)
      ptr = self.lib.sparta_extract_variable(self.spa,name)
      self.check_error()
      if not ptr: return None
      result = ptr[0]
      self.lib.sparta_free(ptr)
      return result
    if type == 1:
      self.lib.sparta_extract_global.restype = POINTER(c_int)
      nlocalptr = self.lib.sparta_extract_global(self.spa,b"nplocal")
      nlocal = nlocalptr[0]
      result = (c_double*nlocal)()
      self.lib.sparta_extract_variable.restype = POINTER(c_double)
      ptr = self.lib.sparta_extract_variable(self.spa,name)
      self.check_error()
      if not ptr: return None
      for i in range(nlocal): result[i] = ptr[i]
      self.lib.sparta_free(ptr)
      return result
    return None
