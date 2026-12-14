#!/bin/bash
# Rebless the gold standard logs in examples/ that the CMake regression
# tests (ctest) compare against.
#
# The gold standards hold only on the platform that blessed them (compiler,
# MPI, OS and rank count all change the last bits, and DSMC amplifies
# them), so rebless on the platform the CI tests on.
#
# regression.py -rebless True replaces the gold standard of each test that
# runs cleanly but fails its comparison; tests that pass, or whose run
# errors out, keep theirs.  A gold standard keeps its file name, so a
# rebless shows up in git as a change to that file.

if [ ! $(basename $(pwd)) = "build" ]; then
    echo "ERROR: This script must be run from the build directory"
    exit 1
fi

if [[ "$1" = "-h" || "$1" = "--help" ]]; then
    echo "Usage:"
    echo "  cd /path/to/sparta/build"
    echo "  /path/to/sparta/tools/testing/rebless.sh [--help] [--rerun-failed]"
    echo "Options:"
    echo "  --help: Print this help menu and exit"
    echo "  --rerun-failed: Skip configuring and building: rerun only the tests"
    echo "                  that failed in the last ctest run in this build"
    echo "                  directory, and rebless the ones that still fail"
    echo "Environment:"
    echo "  SPARTA_REBLESS_PRESET: cmake preset to configure with"
    echo "                         (default: mpi)"
    echo "  SPARTA_REBLESS_CMAKE_ARGS: more cmake arguments"
    echo "                         (default: -DPKG_FFT=ON -DPKG_PYTHON=ON, as the"
    echo "                         CI mpi job, so the fft and python tests run)"
    echo "  SPARTA_REBLESS_JOBS:   parallel make and ctest jobs (default: 4)"
    exit 0
fi

preset=${SPARTA_REBLESS_PRESET:-mpi}
cmake_args=${SPARTA_REBLESS_CMAKE_ARGS--DPKG_FFT=ON -DPKG_PYTHON=ON}
jobs=${SPARTA_REBLESS_JOBS:-4}
rebless_args='-rebless True'

echo "STATUS: Reblessing log files..."
if [ ! "$1" = "--rerun-failed" ]; then
    ############################################################################
    rm -rf CMake*
    cmake -C ../cmake/presets/${preset}.cmake \
        -DSPARTA_ENABLE_TESTING=ON $cmake_args \
        -DSPARTA_DSMC_TESTING_DRIVER_ARGS="$rebless_args" \
        ../cmake || exit 1
    make -j$jobs || exit 1
    ctest -j$jobs
    restore_args=OFF
    ############################################################################
else
    ############################################################################
    if [ ! -f Testing/Temporary/LastTestsFailed.log ]; then
        echo "ERROR: no failed tests recorded here; run ctest first"
        exit 1
    fi
    # Reconfigure only to pass -rebless to the test driver; the sources do
    # not change, so nothing is rebuilt.
    old_args=$(sed -n 's/^SPARTA_DSMC_TESTING_DRIVER_ARGS:[A-Z]*=//p' CMakeCache.txt)
    cmake -DSPARTA_DSMC_TESTING_DRIVER_ARGS="$rebless_args" . > /dev/null || exit 1
    ctest -j$jobs --rerun-failed
    restore_args=${old_args:-OFF}
    ############################################################################
fi

################################################################################
# The tests ran in build/examples/<dir>, on copies of the gold standards.
# Copy every gold standard that a test reblessed (or created) back to
# examples/<dir>.  A test run writes log.mpi_<ranks>.<problem>; gold
# standards are log.<date>.mpi_<ranks>.<problem> or log.gold.mpi_<ranks>.<problem>.
count=0
for log in examples/*/log.*.mpi_*.*; do
    [ -f "$log" ] || continue
    name=$(basename $log)
    case $name in
        log.archive.*) continue ;;
    esac
    src=../$log
    if [ -f "$src" ]; then
        cmp -s "$log" "$src" && continue    # unchanged
    elif [[ $name != log.gold.* ]]; then
        continue                            # not a gold standard of examples/
    fi
    cp "$log" "$src"
    git add "$src"
    echo "  reblessed $src"
    count=$((count+1))
done
################################################################################
# Put the driver arguments back, so a later plain ctest in this build
# directory does not rebless.  Only now: configuring copies examples/ into
# the build directory again, over the gold standards just reblessed there.
cmake -DSPARTA_DSMC_TESTING_DRIVER_ARGS="$restore_args" . > /dev/null
################################################################################
if [ $count -eq 0 ]; then
    echo "STATUS: No log files were re-blessed: every test passed or errored out."
    echo "        Check the ctest output above."
    exit 1
fi
echo "STATUS: $count log files re-blessed. Please review 'git diff --staged'"
