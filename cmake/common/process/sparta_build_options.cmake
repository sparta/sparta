# ##############################################################################
# This file process boolean options set by
# cmake/common/set/sparta_build_options.cmake and sets up the correct SPARTA
# targets based on those options. This file is also responsible for handeling
# dependencies among boolean options.
# ##############################################################################

# ################### BEGIN PROCESS EXTRA OPTIONS ####################
if(SPARTA_ENABLE_ALL_PKGS AND SPARTA_DISABLE_ALL_PKGS)
  message(FATAL_ERROR "SPARTA_ENABLE_ALL_PKGS=SPARTA_DISABLE_ALL_PKGS=ON")
endif()

if(SPARTA_ENABLE_ALL_PKGS)
  foreach(pkg IN LISTS SPARTA_PKG_LIST)
    get_property(
      pkg_help
      CACHE ${pkg}
      PROPERTY HELPSTRING)
    set(${pkg}
        ON
        CACHE STRING "${pkg_help}" FORCE)
  endforeach()
endif()

if(SPARTA_DISABLE_ALL_PKGS)
  foreach(pkg IN LISTS SPARTA_PKG_LIST)
    get_property(
      pkg_help
      CACHE ${pkg}
      PROPERTY HELPSTRING)
    set(${pkg}
        OFF
        CACHE STRING "${pkg_help}" FORCE)
  endforeach()
endif()
# ################### END   PROCESS EXTRA OPTIONS ####################

# ################### BEGIN PROCESS MPI TPL/PKG ####################
if(BUILD_MPI AND PKG_MPI_STUBS)
  message(WARNING "Both BUILD_MPI: ${BUILD_MPI} and PKG_MPI_STUBS: "
                  "${PKG_MPI_STUBS} are selected. Defaulting to PKG_MPI_STUBS.")
endif()

if(BUILD_MPI AND NOT PKG_MPI_STUBS)
  find_package(MPI REQUIRED)
  # TODO: if NOT MPI_FOUND, handle finding mpi installs
  set(TARGET_SPARTA_BUILD_MPI MPI::MPI_CXX)
else()
  set(PKG_MPI_STUBS ON)
  set(BUILD_MPI OFF)
  set(TARGET_SPARTA_BUILD_MPI pkg_mpi_stubs)
endif()
list(APPEND TARGET_SPARTA_BUILD_TPLS ${TARGET_SPARTA_BUILD_MPI})
# ################### END PROCESS MPI TPL/PKG ####################

# ################### BEGIN PROCESS FFT TPL/PKG ####################

if(PKG_FFT)

  if(FFT STREQUAL "OFF")
    set(FFT "KISS" CACHE STRING "Select a FFT TPL for CPU from FFTW3, MKL, or KISS. Default: KISS." FORCE)
  endif()

  set(TARGET_SPARTA_PKG_FFT pkg_fft)
  list(APPEND TARGET_SPARTA_PKGS ${TARGET_SPARTA_PKG_FFT})

  string(TOUPPER ${FFT_KOKKOS} FFT_KOKKOS)

  set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DFFT_${FFT}
                                       ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})

  if(NOT FFT STREQUAL "KISS")
    find_package(${FFT} REQUIRED)

    set(TARGET_SPARTA_BUILD_FFT ${FFT}::${FFT})
    list(APPEND TARGET_SPARTA_BUILD_TPLS ${TARGET_SPARTA_BUILD_FFT})

    set(TARGET_SPARTA_PKG_FFT pkg_fft)
    list(APPEND TARGET_SPARTA_PKGS ${TARGET_SPARTA_PKG_FFT})
  endif()

  if(SPARTA_ENABLE_TESTING)
    set(SPARTA_ENABLED_TEST_SUITES ${SPARTA_ENABLED_TEST_SUITES} "fft")
  endif()

  if(PKG_KOKKOS)
    if(FFT_KOKKOS STREQUAL "OFF")
      set(FFT_KOKKOS "KISS" CACHE STRING "Select a FFT TPL for Kokkos from CUFFT, HIPFFT, FFTW3, MKL, MKL_GPU, or KISS. Default: KISS." FORCE)
    endif()

    string(TOUPPER ${FFT_KOKKOS} FFT_KOKKOS)
    if(USE_EXTERNAL_KOKKOS)
      find_package(Kokkos 5.3.0 REQUIRED CONFIG)
    endif()

    if(FFT_KOKKOS STREQUAL "CUFFT" AND NOT Kokkos_ENABLE_CUDA)
      message(FATAL_ERROR  "FFT_KOKKOS: ${FFT_KOKKOS} requires Kokkos_ENABLE_CUDA: ON.")
    endif()

    if(FFT_KOKKOS STREQUAL "HIPFFT" AND NOT Kokkos_ENABLE_HIP)
      message(FATAL_ERROR  "FFT_KOKKOS: ${FFT_KOKKOS} requires Kokkos_ENABLE_HIP: ON.")
    endif()

    if(FFT_KOKKOS STREQUAL "MKL_GPU" AND NOT Kokkos_ENABLE_SYCL)
      message(FATAL_ERROR  "FFT_KOKKOS: ${FFT_KOKKOS} requires Kokkos_ENABLE_SYCL: ON.")
    endif()

    if(FFT_KOKKOS STREQUAL "FFTW3" OR FFT_KOKKOS STREQUAL "MKL")
      if((NOT Kokkos_ENABLE_SERIAL) AND (NOT Kokkos_ENABLE_OPENMP))
        message(FATAL_ERROR  "FFT_KOKKOS: ${FFT_KOKKOS} requires either Kokkos_ENABLE_OPENMP or Kokkos_ENABLE_SERIAL")
      endif()

      if(Kokkos_ENABLE_CUDA OR Kokkos_ENABLE_HIP OR Kokkos_ENABLE_ROCM OR Kokkos_ENABLE_SYCL)
        message(FATAL_ERROR  "FFT_KOKKOS: ${FFT_KOKKOS} cannot run with a kokkos GPU backend.")
      endif()
    endif()

    if(Kokkos_ENABLE_CUDA)
      if(NOT ((FFT_KOKKOS STREQUAL "KISS") OR (FFT_KOKKOS STREQUAL "CUFFT")))
        message(FATAL_ERROR "The CUDA backend of Kokkos requires either KISS FFT or CUFFT.")
      elseif(FFT_KOKKOS STREQUAL "KISS")
        message(WARNING "Using KISS FFT with the CUDA backend of Kokkos may be sub-optimal.")
      elseif(FFT_KOKKOS STREQUAL "CUFFT")
        find_library(CUFFT_LIBRARY cufft)
        if (CUFFT_LIBRARY STREQUAL "CUFFT_LIBRARY-NOTFOUND")
          message(FATAL_ERROR "Required cuFFT library not found. Check your environment or set CUFFT_LIBRARY to its location")
        endif()
        link_libraries(${CUFFT_LIBRARY})
      endif()
    elseif(Kokkos_ENABLE_HIP)
      if(NOT ((FFT_KOKKOS STREQUAL "KISS") OR (FFT_KOKKOS STREQUAL "HIPFFT")))
        message(FATAL_ERROR "The HIP backend of Kokkos requires either KISS FFT or HIPFFT.")
      elseif(FFT_KOKKOS STREQUAL "KISS")
        message(WARNING "Using KISS FFT with the HIP backend of Kokkos may be sub-optimal.")
      elseif(FFT_KOKKOS STREQUAL "HIPFFT")
        include(DetectHIPInstallation)
        find_package(hipfft REQUIRED)
        link_libraries(hip::hipfft)
      endif()
    elseif(Kokkos_ENABLE_SYCL)
      if(NOT ((FFT_KOKKOS STREQUAL "KISS") OR (FFT_KOKKOS STREQUAL "MKL_GPU")))
        message(FATAL_ERROR "The SYCL backend of Kokkos requires either KISS FFT or MKL_GPU.")
      elseif(FFT_KOKKOS STREQUAL "KISS")
        message(WARNING "Using KISS FFT with the SYCL backend of Kokkos may be sub-optimal.")
      elseif(FFT_KOKKOS STREQUAL "MKL_GPU")
        find_package(MKL REQUIRED)
        link_libraries(mkl_sycl_dft mkl_intel_ilp64 mkl_tbb_thread mkl_core tbb)
      endif()
    endif()

    if(FFT_KOKKOS STREQUAL "FFTW3" OR FFT_KOKKOS STREQUAL "MKL")
      find_package(${FFT_KOKKOS} REQUIRED)
    endif()

    set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DFFT_KOKKOS_${FFT_KOKKOS}
                                         ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})

  endif()

endif()

# ################### BEGIN PROCESS PKGS ####################

if(PKG_KOKKOS)

  # As of version 5.0.0 Kokkos requires C++20
  if(CMAKE_CXX_STANDARD LESS 20)
    message(FATAL_ERROR "The KOKKOS package requires the C++ standard to
  be set to at least C++20")
  endif()

########################################################################
# consistency checks and Kokkos options/settings required by SPARTA
if(Kokkos_ENABLE_HIP)
  option(Kokkos_ENABLE_HIP_MULTIPLE_KERNEL_INSTANTIATIONS "Enable multiple kernel instantiations with HIP" ON)
  mark_as_advanced(Kokkos_ENABLE_HIP_MULTIPLE_KERNEL_INSTANTIATIONS)
  option(Kokkos_ENABLE_ROCTHRUST "Use RoCThrust library" ON)
  mark_as_advanced(Kokkos_ENABLE_ROCTHRUST)
endif()

if(Kokkos_ENABLE_SERIAL)
  if(NOT (Kokkos_ENABLE_OPENMP OR Kokkos_ENABLE_THREADS OR
    Kokkos_ENABLE_CUDA OR Kokkos_ENABLE_HIP OR Kokkos_ENABLE_SYCL
    OR Kokkos_ENABLE_OPENMPTARGET))
  option(Kokkos_ENABLE_ATOMICS_BYPASS "Disable atomics for Kokkos Serial Backend" ON)
  mark_as_advanced(Kokkos_ENABLE_ATOMICS_BYPASS)
  endif()
endif()
########################################################################

  set(TARGET_SPARTA_PKG_KOKKOS pkg_kokkos)
  list(APPEND TARGET_SPARTA_PKGS ${TARGET_SPARTA_PKG_KOKKOS})
  set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DSPARTA_KOKKOS
                                       ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})
  # SPARTA_KOKKOS_EXACT makes the KOKKOS package reproduce non-KOKKOS results
  # exactly, which allows the KOKKOS build to be regression tested against the
  # existing (non-KOKKOS) gold-standard log files.
  if(SPARTA_KOKKOS_EXACT)
    set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DSPARTA_KOKKOS_EXACT
                                         ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})
  endif()
  # SPARTA_KOKKOS_FIXED_LISTS restores the fixed-size KKCopy arrays for the
  # per-type tally compute lists instead of runtime-sized device buffers.  The
  # buffers lift the instance caps; the arrays keep every compute inside the
  # kernel functor.  Which performs better is hardware-dependent -- functor
  # size trades against occupancy and data locality -- so both are buildable.
  if(SPARTA_KOKKOS_FIXED_LISTS)
    set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DSPARTA_KOKKOS_FIXED_LISTS
                                         ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})
  endif()
  # PKG_KOKKOS depends on BUILD_KOKKOS
  set(BUILD_KOKKOS ON)
endif()

if(PKG_VTK)
  set(TARGET_SPARTA_PKG_VTK pkg_vtk)
  list(APPEND TARGET_SPARTA_PKGS ${TARGET_SPARTA_PKG_VTK})
  set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DSPARTA_VTK
                                       ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})
  # PKG_VTK depends on the VTK third-party library
  set(BUILD_VTK ON)
  # the examples/vtk regression suite requires the VTK dump styles
  if(SPARTA_ENABLE_TESTING)
    set(SPARTA_ENABLED_TEST_SUITES ${SPARTA_ENABLED_TEST_SUITES} "vtk")
  endif()
endif()
# ################### END PROCESS PKGS ####################

# ################### BEGIN PROCESS TPLS ####################
if(BUILD_KOKKOS)
  # The 2 lines below find an install version of Kokkos. We are using and
  # in-tree copy of kokkos in sparta for now. find_package(KOKKOS REQUIRED)
  # set(TARGET_SPARTA_BUILD_KOKKOS Kokkos::kokkos)
  if(USE_EXTERNAL_KOKKOS)
    find_package(Kokkos 5.3.0 REQUIRED CONFIG)
    set(TARGET_SPARTA_BUILD_KOKKOS Kokkos::kokkos)
  else()
    set(TARGET_SPARTA_BUILD_KOKKOS kokkos)
  endif()
  list(APPEND TARGET_SPARTA_BUILD_TPLS ${TARGET_SPARTA_BUILD_KOKKOS})
  # BUILD_KOKKOS does not depend on PKG_KOKKOS, do not attempt to resolve
  # dependency
endif()

if(BUILD_JPEG)
  find_package(JPEG REQUIRED)
  set(TARGET_SPARTA_BUILD_JPEG JPEG::JPEG)
  list(APPEND TARGET_SPARTA_BUILD_TPLS ${TARGET_SPARTA_BUILD_JPEG})
  set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DSPARTA_JPEG
                                       ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})
endif()

if(BUILD_PNG)
  find_package(PNG REQUIRED)
  set(TARGET_SPARTA_BUILD_PNG PNG::PNG)
  list(APPEND TARGET_SPARTA_BUILD_TPLS ${TARGET_SPARTA_BUILD_PNG})
  set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DSPARTA_PNG
                                       ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})
endif()

if(BUILD_VTK)
  # VTK 9+ uses component-based modules; set VTK_ROOT (CMP0074 is NEW) to
  # point at a non-standard install.  VTK_LIBRARIES holds the module targets.
  find_package(VTK REQUIRED
               COMPONENTS CommonCore CommonDataModel IOLegacy IOXML)
  set(TARGET_SPARTA_BUILD_VTK ${VTK_LIBRARIES})
  list(APPEND TARGET_SPARTA_BUILD_TPLS ${TARGET_SPARTA_BUILD_VTK})
  set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DSPARTA_VTK
                                       ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})
endif()

if(PKG_PYTHON)

  set(TARGET_SPARTA_PKG_PYTHON pkg_python)
  list(APPEND TARGET_SPARTA_PKGS ${TARGET_SPARTA_PKG_PYTHON})
  set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DSPARTA_PYTHON
                                       ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})

  if(NOT Python_INTERPRETER)
    find_package(Python COMPONENTS Interpreter)
  endif()
  find_package(Python REQUIRED COMPONENTS Interpreter Development)
  link_libraries(Python::Python)
  set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DSPARTA_PYTHON
                                       ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})

  if(SPARTA_ENABLE_TESTING)
    set(SPARTA_ENABLED_TEST_SUITES ${SPARTA_ENABLED_TEST_SUITES} "python")
  endif()
endif()

# ################### END PROCESS TPLS ####################

# ################### BEGIN COMBINE CXX FLAGS ####################
set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS ${SPARTA_CXX_COMPILE_FLAGS}
                                     ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})
# ################### END   COMBINE CXX FLAGS ####################

# ################### BEGIN PROCESS INTEGER SIZES ####################
# SPARTA_SIZES is small, big (default) or bigbig, in either case, as the
# -DSPARTA_SMALL, -DSPARTA_BIG or -DSPARTA_BIGBIG of a make build (see
# src/spatype.h), and adds that flag.  A size flag given directly in
# SPARTA_CXX_COMPILE_FLAGS or SPARTA_DEFAULT_CXX_COMPILE_FLAGS, the older
# way, is accepted when it agrees
string(TOUPPER "${SPARTA_SIZES}" SPARTA_SIZES_UPPER)
string(TOLOWER "${SPARTA_SIZES}" SPARTA_SIZES_LOWER)
list(FIND SPARTA_SIZES_VALUES "${SPARTA_SIZES_LOWER}" SPARTA_SIZES_INDEX)
if(SPARTA_SIZES_INDEX LESS 0)
  string(REPLACE ";" ", " SPARTA_SIZES_LIST "${SPARTA_SIZES_VALUES}")
  message(FATAL_ERROR "Invalid value '${SPARTA_SIZES}' for option SPARTA_SIZES; "
                      "possible values are: ${SPARTA_SIZES_LIST}")
endif()
set(SPARTA_SIZE_FLAGS ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})
list(FILTER SPARTA_SIZE_FLAGS INCLUDE REGEX "^-DSPARTA_(SMALL|BIG|BIGBIG)$")
list(REMOVE_DUPLICATES SPARTA_SIZE_FLAGS)
list(LENGTH SPARTA_SIZE_FLAGS SPARTA_NSIZE_FLAGS)
if(SPARTA_NSIZE_FLAGS GREATER 1)
  message(FATAL_ERROR "Conflicting integer size flags ${SPARTA_SIZE_FLAGS}: "
                      "set only SPARTA_SIZES")
elseif(SPARTA_NSIZE_FLAGS EQUAL 1)
  # the default SPARTA_SIZES=big yields to an explicit flag
  if(NOT SPARTA_SIZE_FLAGS STREQUAL "-DSPARTA_${SPARTA_SIZES_UPPER}"
     AND NOT SPARTA_SIZES_UPPER STREQUAL "BIG")
    message(FATAL_ERROR "SPARTA_SIZES=${SPARTA_SIZES} conflicts with "
                        "${SPARTA_SIZE_FLAGS} in the compile flags")
  endif()
  string(REPLACE "-DSPARTA_" "" SPARTA_SIZES_USED "${SPARTA_SIZE_FLAGS}")
  string(TOLOWER "${SPARTA_SIZES_USED}" SPARTA_SIZES_USED)
else()
  list(APPEND SPARTA_DEFAULT_CXX_COMPILE_FLAGS -DSPARTA_${SPARTA_SIZES_UPPER})
  set(SPARTA_SIZES_USED ${SPARTA_SIZES_LOWER})
endif()
# ################### END   PROCESS INTEGER SIZES ####################

if(BUILD_MPI)
  set_property(
    TARGET ${TARGET_SPARTA_BUILD_MPI}
    PROPERTY INTERFACE_COMPILE_OPTIONS ${SPARTA_DEFAULT_CXX_COMPILE_FLAGS})
endif()

if(SPARTA_CTEST_CONFIGS)
  string(REPLACE " " ";" SPARTA_CTEST_CONFIGS "${SPARTA_CTEST_CONFIGS}")
endif()
