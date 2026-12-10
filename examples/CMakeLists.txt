if(SPARTA_ENABLE_TESTING)
    include(${SPARTA_CMAKE_COMMON_DIR}/test/sparta_test_utils.cmake)

    file(GLOB SUITE_DIRS CONFIGURE_DEPENDS ${SPARTA_ENABLED_TEST_SUITES})
    file(COPY ${SUITE_DIRS} DESTINATION ${SPARTA_BINARY_DIR}/examples)

    foreach(SUITE ${SPARTA_ENABLED_TEST_SUITES})
        if(SPARTA_CTEST_CONFIGS)
            foreach(config ${SPARTA_CTEST_CONFIGS})
                # message("sparta_add_all_tests_to_config(${__DEFAULT_MPI_RANKS}
                # ${config})")
                sparta_add_all_tests_to_config("${__DEFAULT_MPI_RANKS}" "${config}" ${CMAKE_CURRENT_SOURCE_DIR}/${SUITE})
            endforeach()
        endif()
        sparta_add_all_tests_to_config("${__DEFAULT_MPI_RANKS}" "" ${CMAKE_CURRENT_SOURCE_DIR}/${SUITE})
    endforeach()

    # sparta_test_chain(writer reader): the reader input reads files the
    # writer input writes, under fixed names in the suite's run directory,
    # which the 1-rank and 4-rank copies of both tests share.  Make ctest
    # run writer then reader for one rank count, then for the next, never
    # two of them at once, and add the writer whenever the reader is
    # selected on its own (ctest -R, --rerun-failed).
    function(sparta_test_chain writer reader)
        if(BUILD_MPI)
            set(__ranks ${__DEFAULT_MPI_RANKS})
        else()
            set(__ranks "1")
        endif()
        set(__previous "")
        foreach(__rank IN LISTS __ranks)
            if(BUILD_MPI)
                set(__suffix ".mpi_${__rank}")
            else()
                set(__suffix "")
            endif()
            set(__w ${SPARTA_MACHINE}.${writer}${__suffix})
            set(__r ${SPARTA_MACHINE}.${reader}${__suffix})
            if(TEST ${__w} AND TEST ${__r})
                set_tests_properties(${__w} PROPERTIES FIXTURES_SETUP ${__w})
                set_tests_properties(${__r} PROPERTIES FIXTURES_REQUIRED ${__w})
                if(__previous)
                    set_tests_properties(${__w} PROPERTIES DEPENDS ${__previous})
                endif()
                set(__previous ${__r})
            endif()
        endforeach()
    endfunction()

    sparta_test_chain(in.custom.cube.read in.custom.cube.read.restart)
    sparta_test_chain(in.custom.cube.set in.custom.cube.set.restart)
    sparta_test_chain(in.custom.step.read in.custom.step.read.restart)
    sparta_test_chain(in.custom.step.set in.custom.step.set.restart)
    sparta_test_chain(in.exp2imp.axi.spherecone.readback
                      in.exp2imp.axi.spherecone.readback2)
endif()
