cmake_minimum_required(VERSION 3.16.0)

project(SPARTA)

# like LAMMPS, default to a RelWithDebInfo build when neither a build type nor
# compiler flags are given, so -g only comes with RelWithDebInfo and Debug
# builds.  Presets that set CMAKE_CXX_FLAGS themselves get no default build
# type; of those, only the *_debug presets add -g.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CXX_FLAGS)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Choose the type of build, options are: None Debug Release RelWithDebInfo MinSizeRel." FORCE)
endif()

# compiling, installing, or running SPARTA as superuser (root) is strongly
# discouraged, so warn about it.  Adapted from LAMMPS.
if(CMAKE_HOST_UNIX)
  execute_process(COMMAND id -u OUTPUT_VARIABLE _SPARTA_USER_ID
                  OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(_SPARTA_USER_ID STREQUAL "0")
    message(WARNING "SPARTA is being configured as superuser (root). Compiling, "
      "installing, or running SPARTA as superuser is strongly discouraged.\n"
      "For more information see the section \"Security considerations\" of "
      "the SPARTA manual (doc/src/Section_security.rst).")
  endif()
endif()

set(SPARTA_BUILD_VER "1.0.0")
set(SPARTA_API_VER "1")

# ######### BEGIN CMAKE POLICY SETTINGS ##########
message(STATUS "Setting policy CMP0074 to use <TPL>_ROOT variables")
cmake_policy(SET CMP0074 NEW)

if(POLICY CMP0144)
  cmake_policy(SET CMP0144 NEW)
endif()
# ######### END CMAKE POLICY SETTINGS ##########

# we require C++11 without extensions. Kokkos requires at least C++20 (currently)
if(NOT CMAKE_CXX_STANDARD)
  set(CMAKE_CXX_STANDARD 11)
endif()
if(CMAKE_CXX_STANDARD LESS 11)
  message(FATAL_ERROR "C++ standard must be set to at least 11")
endif()
if(PKG_KOKKOS AND (CMAKE_CXX_STANDARD LESS 20))
  set(CMAKE_CXX_STANDARD 20)
endif()
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF CACHE BOOL "Use compiler extensions")

# C++11 is guaranteed above, so use std::unordered_map for the grid/surf
# hashes instead of the pre-C++11 TR1 fallback, which no longer exists in
# some standard libraries (e.g. libc++ on macOS)
add_compile_definitions(SPARTA_UNORDERED_MAP)

# ugly hacks for MSVC which by default always reports an old C++ standard in the __cplusplus macro
# and prints lots of pointless warnings about "unsafe" functions
if(MSVC)
  if((CMAKE_CXX_COMPILER_ID STREQUAL "MSVC") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
    add_compile_options(/Zc:__cplusplus)
    add_compile_options(/wd4244)
    add_compile_options(/wd4267)
    add_compile_options(/wd4250)
    add_compile_options(/EHsc)
  endif()
  add_compile_definitions(_CRT_SECURE_NO_WARNINGS)
endif()

# ######### BEGIN SET COMMON DIRS ##########
set(SPARTA_TPL_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../lib)
set(SPARTA_SRC_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../src)
set(SPARTA_EXAMPLES_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../examples)
set(SPARTA_TOOLS_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../tools)
set(PARAVIEW_TOOLS_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../tools/paraview)
set(SPARTA_DSMC_TESTING_EXAMPLES_DIR ${SPARTA_DSMC_TESTING_PATH}/examples)
set(SPARTA_CMAKE_DIR ${CMAKE_CURRENT_SOURCE_DIR})
set(CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/Modules)
set(SPARTA_CMAKE_COMMON_DIR ${SPARTA_CMAKE_DIR}/common)
# ######### END   SET COMMON DIRS ##########

# ######### BEGIN CHECK BUILD DIRECTORY ##########
# Refuse to generate into the SPARTA source tree.
#
# The usual source == binary test is not sufficient here, because the CMake
# source directory is sparta/cmake rather than the repo root.  Running
# "cmake /path/to/sparta/cmake" from sparta/src therefore looks like a
# normal out-of-source build to CMake, and the generated Makefile silently
# overwrites the hand-written src/Makefile used by the gnumake build.
# Check the directories that hold files CMake would clobber.
get_filename_component(SPARTA_REAL_BINARY_DIR ${CMAKE_BINARY_DIR} REALPATH)
get_filename_component(SPARTA_REAL_CMAKE_DIR ${SPARTA_CMAKE_DIR} REALPATH)
get_filename_component(SPARTA_REAL_SRC_DIR ${SPARTA_SRC_DIR} REALPATH)
get_filename_component(SPARTA_REAL_ROOT_DIR ${SPARTA_CMAKE_DIR}/.. REALPATH)

foreach(dir ${SPARTA_REAL_CMAKE_DIR} ${SPARTA_REAL_SRC_DIR}
             ${SPARTA_REAL_ROOT_DIR})
  if(SPARTA_REAL_BINARY_DIR STREQUAL dir)
    message(
      FATAL_ERROR
        "Refusing to build in ${SPARTA_REAL_BINARY_DIR}, which is part of the "
        "SPARTA source tree. Generating here would overwrite files tracked in "
        "git, such as src/Makefile. Create a separate build directory "
        "instead:\n"
        "  mkdir build && cd build\n"
        "  cmake ${SPARTA_REAL_CMAKE_DIR}\n"
        "Remove the CMakeCache.txt and CMakeFiles/ that this run left behind, "
        "and restore any overwritten file with git checkout.")
  endif()
endforeach()
# ######### END   CHECK BUILD DIRECTORY ##########

# ######### BEGIN SET CMAKE DEFAULTS ##########
include(${SPARTA_CMAKE_COMMON_DIR}/set/sparta_cmake_defaults.cmake)
# ######### END   SET CMAKE DEFAULTS ##########

# ######### BEGIN SET SPARTA OPTIONS ##########
include(${SPARTA_CMAKE_COMMON_DIR}/set/sparta_options.cmake)
# ######### END   SET SPARTA OPTIONS ##########

# Include CTest in top-level CMakeLists. Tests are configured and added in
# examples/CMakeLists.txt
if(SPARTA_ENABLE_TESTING OR SPARTA_DSMC_TESTING_PATH)
  if(SPARTA_DSMC_TESTING_PATH)
    file(COPY ${SPARTA_DSMC_TESTING_PATH}/cmake/CTestConfig.cmake
         DESTINATION ${CMAKE_CURRENT_SOURCE_DIR})
  endif()
  include(CTest)
endif()

if(SPARTA_MULTIBUILD_CONFIGS)
  message(STATUS "SPARTA multibuild detected")

  include(ExternalProject)
  file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/CTestTestfile.cmake
       "# CMake generated Testfile for\n")
  file(APPEND ${CMAKE_CURRENT_BINARY_DIR}/CTestTestfile.cmake
       "# Source directory: ${SPARTA_CMAKE_DIR}\n")
  file(APPEND ${CMAKE_CURRENT_BINARY_DIR}/CTestTestfile.cmake
       "# Build directory: ${CMAKE_CURRENT_BINARY_DIR}\n")
  get_filename_component(SPARTA_MULTIBUILD_PRESET_DIR_ABSOLUTE
                         ${SPARTA_MULTIBUILD_PRESET_DIR} ABSOLUTE)

  foreach(BUILD_TYPE ${SPARTA_MULTIBUILD_CONFIGS})
    message(STATUS "Adding multibuild configuration: ${BUILD_TYPE}...")
    ExternalProject_Add(
      ${BUILD_TYPE}
      SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
      CONFIGURE_COMMAND
        ${CMAKE_COMMAND} -DSPARTA_CMAKE_DIR=${SPARTA_CMAKE_DIR} -C
        ${SPARTA_MULTIBUILD_PRESET_DIR_ABSOLUTE}/${BUILD_TYPE}.cmake
        ${SPARTA_CMAKE_DIR}
      INSTALL_COMMAND "")
    file(APPEND ${CMAKE_CURRENT_BINARY_DIR}/CTestTestfile.cmake
         "subdirs(\"${BUILD_TYPE}-prefix/src/${BUILD_TYPE}-build\")\n")
  endforeach()

  return()
endif()

set(TARGET_SPARTA spa_${SPARTA_MACHINE})

set(TARGET_SPARTA_LIB sparta_${SPARTA_MACHINE})
if(BUILD_SHARED_LIBS)
  # Force PIC so intermediate static package libs link into the shared libsparta
  set(CMAKE_POSITION_INDEPENDENT_CODE ON)
  set(TARGET_SPARTA_LIB_LINK "libsparta${CMAKE_SHARED_LIBRARY_SUFFIX}")
  set(TARGET_SPARTA_LIB_NAME
      "libsparta_${SPARTA_MACHINE}${CMAKE_SHARED_LIBRARY_SUFFIX}")
else()
  set(TARGET_SPARTA_LIB_LINK "libsparta${CMAKE_STATIC_LIBRARY_SUFFIX}")
  set(TARGET_SPARTA_LIB_NAME
      "libsparta_${SPARTA_MACHINE}${CMAKE_STATIC_LIBRARY_SUFFIX}")
endif()

# ######### BEGIN LIST AND EXIT ##########
if(SPARTA_LIST_PKGS OR SPARTA_LIST_TPLS)
  if(SPARTA_LIST_PKGS)
    message(STATUS "SPARTA Packages:")
    foreach(opt IN LISTS SPARTA_PKG_LIST)
      get_property(
        opt_help
        CACHE ${opt}
        PROPERTY HELPSTRING)
      message(STATUS "  // ${opt_help}")
      message(STATUS "  ${opt}=${${opt}}")
    endforeach()
    message(STATUS "")
  endif()

  if(SPARTA_LIST_TPLS)
    message(STATUS "SPARTA TPLs:")
    foreach(opt IN LISTS SPARTA_BUILD_TPL_LIST)
      get_property(
        opt_help
        CACHE ${opt}
        PROPERTY HELPSTRING)
      message(STATUS "  // ${opt_help}")
      message(STATUS "  ${opt}=${${opt}}")
    endforeach()
  endif()
  # EXIT
  return()
endif()
# ######### END LIST AND EXIT ##########

# ######### BEGIN PROCESS SPARTA OPTIONS ##########
include(${SPARTA_CMAKE_COMMON_DIR}/process/sparta_build_options.cmake)
include(${SPARTA_CMAKE_COMMON_DIR}/process/kokkos_host_only.cmake)
# ######### END   PROCESS SPARTA OPTIONS ##########

# ######### BEGIN PRINT SPARTA OPTIONS ##########
include(${SPARTA_CMAKE_COMMON_DIR}/print/sparta_options.cmake)
# ######### END   PRINT SPARTA OPTIONS ##########

# ######### BEGIN TEST PARAVIEW SPARTA OPTIONS ##########
include(${SPARTA_CMAKE_COMMON_DIR}/test/sparta_test_paraview.cmake)
# ######### END   TEST PARAVIEW SPARTA OPTIONS ##########

# ######### BEGIN TEST VTK READBACK SPARTA OPTIONS ##########
include(${SPARTA_CMAKE_COMMON_DIR}/test/sparta_test_vtk.cmake)
# ######### END   TEST VTK READBACK SPARTA OPTIONS ##########

add_subdirectory(${SPARTA_SRC_DIR} ${CMAKE_CURRENT_BINARY_DIR}/src)
add_subdirectory(${PARAVIEW_TOOLS_DIR} ${CMAKE_CURRENT_BINARY_DIR}/paraview)
add_subdirectory(${SPARTA_EXAMPLES_DIR} ${CMAKE_CURRENT_BINARY_DIR}/examples)
if(SPARTA_DSMC_TESTING_PATH)
  add_subdirectory(${SPARTA_DSMC_TESTING_EXAMPLES_DIR}
                   ${CMAKE_CURRENT_BINARY_DIR}/dsmc_testing/examples)
endif()
