# ##############################################################################
# This file sets common default options that all sparta builds use. These
# options can be overridden at configure time via `cmake -DVAR=VAL` or `cmake -C
# /path/to/preset/presets.cmake`
# ##############################################################################
set(SPARTA_DEFAULT_CXX_COMPILE_FLAGS
    -DSPARTA_GZIP
    CACHE
      STRING
      "Compiler flags used when building object files for the \"spa_\" executable"
)

set(SPARTA_MACHINE
    ""
    CACHE
      STRING
      "Suffix to append to spa binary (WON'T enable any features automatically)"
)

if(SPARTA_ENABLE_TESTING)
  set(SPARTA_ENABLED_TEST_SUITES
      "ablation"
      "adapt"
      "vibrate"
      "surf_collide"
      "surf"
      "surf_react_adsorb"
      "step"
      "spiky"
      "sphere"
      "jagged"
      "implicit"
      "free"
      "flowfile"
      "emit"
      "collide"
      "circle"
      "chem"
      "cylinder"
      "axi"
      "ambi"
      "relax_const"
      "relax_variable"
      "thermostat"
      "bfield"
      "adjust_temp"
      "shock_tube"
      "variable_timestep"
      "surf_react_heatflux"
      "chem_rates"
      "custom"
      "tally_computes"
      "ambi_3body"
      "regions"
      "qk"
      "explicit2implicit"
      "mfp_mct"
      "optmove"
      "torque"
      "forcing")
  # suites whose inputs need an optional package (fft, python, vtk) are
  # added in common/process/sparta_build_options.cmake when it is enabled

  # Tests that are not run.  Every other input in an enabled suite runs, in
  # about two minutes or less at one MPI rank.
  set(SPARTA_DISABLED_TESTS
      "in.cylinder" # runs out of memory on a 16 GB machine
      # need sdata.20x20x10x10x10, a 33 MB surface file made by
      # tools/jagged3d.py (see jagged/README), and run long
      "in.jagged.3d"
      "in.jagged.3d.distributed"
      # needs binary.101x101x101 (tools/implicit_grid.py, see implicit/README)
      # and runs about 2.5 minutes at one rank
      "in.implicit.3d.big"
  )
  # Tests that read files another test writes run after it; see
  # sparta_test_chain() in examples/CMakeLists.txt.

  # When running the KOKKOS regression tests (SPARTA_KOKKOS_EXACT, run with
  # "-k on -sf kk"), skip the inputs that use features which are not yet
  # KOKKOS-enabled and would error out at run time. These tests still run in
  # the non-KOKKOS configurations.
  if(SPARTA_KOKKOS_EXACT)
    list(APPEND SPARTA_DISABLED_TESTS
        # VTK dump styles have no KOKKOS variant
        "in.vtk"
        "in.vtk.3d"
    )
  endif()

  list(APPEND __DEFAULT_MPI_RANKS "1")
  list(APPEND __DEFAULT_MPI_RANKS "4")
endif()
