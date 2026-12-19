include(../CMake_UnityBuild.txt)


file(   GLOB_RECURSE
        TEST_FILES
        advection/*.cpp
        boundaries/*.cpp
        collision/*.cpp
        collision_advanced/*.cpp
        problemdescription/*.cpp
        smoothing/*.cpp
        solver/*.cpp
        stencils/*.cpp
        timeintegration/*.cpp
        utilities/*.cpp
        )
      
     
      
#
# set variable TEST_TARGET (only used in this file)
#
set(    TEST_TARGET 
        NATriuM_UnitTest_exe
        )
        
set(    INTEGRATION_TEST_TARGET 
        NATriuM_Test
        ) 
 


enable_unity_build(${TEST_TARGET} TEST_FILES)

#
# Specify a target:
#
ADD_EXECUTABLE( ${TEST_TARGET} 
                MainTest.cpp
                ${TEST_FILES}
                )

ADD_EXECUTABLE( ${INTEGRATION_TEST_TARGET} 
                integrationtest/start-test.cpp
                integrationtest/IntegrationTestCases.h
                integrationtest/IntegrationTestCases.cpp       
                )

#
# make executable
#
deal_ii_setup_target( ${TEST_TARGET} )     
deal_ii_setup_target( ${INTEGRATION_TEST_TARGET} )
                
#
# link natrium library to executable
#           
include_directories( ${PROJECT_SOURCE_DIR}/library
                     /usr/include/boost
                     )

target_link_libraries(  ${TEST_TARGET}
                        natrium
                       ${Boost_FILESYSTEM_LIBRARY}
                       ${Boost_SYSTEM_LIBRARY}
                       ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
                       ${Boost_PROGRAM_OPTIONS_LIBRARY}
                        ) 
                        
target_link_libraries(  ${INTEGRATION_TEST_TARGET}
                        natrium
                       ${Boost_FILESYSTEM_LIBRARY}
                       ${Boost_SYSTEM_LIBRARY}
                       ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
                       ${Boost_PROGRAM_OPTIONS_LIBRARY}
                       
                        )                        
                       

add_test(NAME unit COMMAND ${TEST_TARGET})
set_tests_properties(unit PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
# Keep each report even if a different case throws or aborts MPI.
foreach(id IN ITEMS 1 2 3 4 5 6 7 8 9 10 11 12 13
                    14.bgk 14.incompressible 14.steady 14.mrt 14.regularized 15)
    set(report_dir "${CMAKE_CURRENT_BINARY_DIR}/integration-${id}")
    file(MAKE_DIRECTORY "${report_dir}")
    add_test(NAME integration-${id} COMMAND ${INTEGRATION_TEST_TARGET} --case ${id})
    set_tests_properties(integration-${id} PROPERTIES
        WORKING_DIRECTORY "${report_dir}" RUN_SERIAL TRUE TIMEOUT 300 LABELS integration)
endforeach()

# A process-level test can check MPI_Finalized after the outer scope exits.
add_executable(natrium_mpi_shutdown runtime/mpi_shutdown.cpp)
deal_ii_setup_target(natrium_mpi_shutdown)
target_link_libraries(natrium_mpi_shutdown natrium Boost::filesystem Boost::system Boost::program_options)
add_test(NAME mpi_shutdown COMMAND natrium_mpi_shutdown)
