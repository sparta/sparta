# mpi = Linux box/cluster, g++, installed MPI

include(${CMAKE_CURRENT_LIST_DIR}/mpi.cmake)
# ################### BEGIN SPARTA OPTIONS ####################
set(SPARTA_MACHINE
    mpi_big
    CACHE STRING
          "Descriptive string to describe \"spa_\" executable configuration"
          FORCE)
set(SPARTA_SIZES bigbig CACHE STRING "" FORCE)
# ################### END   SPARTA OPTIONS ####################
