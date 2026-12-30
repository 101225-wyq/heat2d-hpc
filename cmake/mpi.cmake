# The negative test requires both a nonzero exit and our own diagnostic.
# A failed mpiexec launch alone must not count as success.
if(CMAKE_SCRIPT_MODE_FILE)
    execute_process(COMMAND "${launcher}" "${np}" 2 ${before} "${binary}" ${after} 5 1 2 1
                    RESULT_VARIABLE rc ERROR_VARIABLE diagnostic)
    if(NOT rc MATCHES "^[1-9][0-9]*$" OR NOT diagnostic MATCHES "more MPI ranks than interior rows")
        message(FATAL_ERROR "unexpected exit ${rc} or diagnostic: ${diagnostic}")
    endif()
    return()
endif()

find_package(MPI REQUIRED COMPONENTS CXX)
add_executable(heat2d_mpi src/mpi.cpp)
target_link_libraries(heat2d_mpi PRIVATE diffusion MPI::MPI_CXX)
if(BUILD_TESTING)
    foreach(p RANGE 1 4)
        add_test(NAME mpi_${p}
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${p}
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:heat2d_mpi> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(mpi_${p} PROPERTIES PROCESSORS ${p} TIMEOUT 30)
    endforeach()
    foreach(method immediate split overlap)
        add_test(NAME mpi_${method}_verify
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3
                         ${MPIEXEC_PREFLAGS} $<TARGET_FILE:heat2d_mpi> ${MPIEXEC_POSTFLAGS}
                         --exchange ${method} verify)
        set_tests_properties(mpi_${method}_verify PROPERTIES PROCESSORS 3 TIMEOUT 60)
    endforeach()
    add_test(NAME mpi_reject_empty
             COMMAND ${CMAKE_COMMAND} "-Dlauncher=${MPIEXEC_EXECUTABLE}" "-Dnp=${MPIEXEC_NUMPROC_FLAG}"
                     "-Dbefore=${MPIEXEC_PREFLAGS}" "-Dafter=${MPIEXEC_POSTFLAGS}"
                     "-Dbinary=$<TARGET_FILE:heat2d_mpi>" -P "${CMAKE_CURRENT_LIST_FILE}")
    set_tests_properties(mpi_reject_empty PROPERTIES PROCESSORS 2 TIMEOUT 30)
endif()
