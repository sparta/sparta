# VTK read-back test: tools/testing/vtk_readback.py runs SPARTA with every
# VTK dump style, format and encoding and reads the files back with the
# readers of the "vtk" Python package (pip install vtk), comparing them
# with text dumps of the same data

set(SPARTA_VTK_READBACK_PYTHON "" CACHE FILEPATH
    "Python interpreter with the vtk package, for the VTK read-back test")

if(SPARTA_ENABLE_VTK_READBACK_TESTING)
  if(NOT SPARTA_ENABLE_TESTING)
    message(FATAL_ERROR
      "SPARTA_ENABLE_TESTING must be enabled when SPARTA_ENABLE_VTK_READBACK_TESTING is enabled")
  endif()

  if(SPARTA_VTK_READBACK_PYTHON STREQUAL "")
    find_package(Python REQUIRED COMPONENTS Interpreter)
    set(__vtk_python ${Python_EXECUTABLE})
  else()
    set(__vtk_python ${SPARTA_VTK_READBACK_PYTHON})
  endif()

  execute_process(
    COMMAND ${__vtk_python} -c
            "import vtk; print(vtk.vtkVersion.GetVTKVersion())"
    RESULT_VARIABLE __vtk_result
    OUTPUT_VARIABLE __vtk_version
    OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(NOT __vtk_result EQUAL 0)
    message(FATAL_ERROR
      "${__vtk_python} cannot import the vtk package: install it (pip install vtk) or set SPARTA_VTK_READBACK_PYTHON to a Python that has it")
  endif()
  message(STATUS "VTK read-back test: ${__vtk_python}, VTK ${__vtk_version}")

  if(BUILD_ZLIB)
    set(__vtk_zlib --zlib)
  else()
    set(__vtk_zlib "")
  endif()

  if(BUILD_MPI)
    set(__vtk_ranks 1 4)
  else()
    set(__vtk_ranks 1)
  endif()

  foreach(__ranks ${__vtk_ranks})
    if(BUILD_MPI)
      set(__spa ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${__ranks} --oversubscribe
                --bind-to none $<TARGET_FILE:${TARGET_SPARTA}>)
    else()
      set(__spa $<TARGET_FILE:${TARGET_SPARTA}>)
    endif()
    string(REPLACE ";" " " __spa "${__spa}")
    set(__name ${SPARTA_MACHINE}.vtk_readback.mpi_${__ranks})
    add_test(
      NAME ${__name}
      COMMAND ${__vtk_python} ${SPARTA_TOOLS_DIR}/testing/vtk_readback.py
              --spa "${__spa}" --nprocs ${__ranks}
              --data ${SPARTA_EXAMPLES_DIR}/vtk
              --workdir ${CMAKE_CURRENT_BINARY_DIR}/vtk_readback/mpi_${__ranks}
              ${__vtk_zlib})
    set_tests_properties(${__name} PROPERTIES PROCESSORS ${__ranks}
                                              TIMEOUT 900)
  endforeach()
endif()
