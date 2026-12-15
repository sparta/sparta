# chama_big = mpic++, OpenMPI (with default modules), BIGBIG setting

include(${CMAKE_CURRENT_LIST_DIR}/chama.cmake)
# ################### BEGIN SPARTA OPTIONS ####################
set(SPARTA_MACHINE
    chama_big
    CACHE STRING
          "Descriptive string to describe \"spa_\" executable configuration"
          FORCE)
set(SPARTA_SIZES bigbig CACHE STRING "" FORCE)
# ################### END   SPARTA OPTIONS ####################
