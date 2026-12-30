if(HEAT2D_OPENMP)
    target_sources(diffusion_omp PRIVATE src/material_omp.cpp)
    add_executable(heat2d_material_omp src/material_cli.cpp)
    target_compile_definitions(heat2d_material_omp PRIVATE HEAT2D_MATERIAL_OMP)
    target_link_libraries(heat2d_material_omp PRIVATE diffusion_omp)
    if(BUILD_TESTING)
        add_executable(material_omp_tests tests/material_parallel.cpp)
        target_link_libraries(material_omp_tests PRIVATE diffusion_omp)
        foreach(p 1 2 4 8)
            add_test(NAME material_omp_${p} COMMAND material_omp_tests)
            set_tests_properties(material_omp_${p} PROPERTIES PROCESSORS ${p} TIMEOUT 90
                ENVIRONMENT "OMP_NUM_THREADS=${p};OMP_DYNAMIC=false;OMP_WAIT_POLICY=PASSIVE")
        endforeach()
        if(Python3_Interpreter_FOUND)
            add_test(NAME material_omp_cli COMMAND ${Python3_EXECUTABLE} -B
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/material_parallel_cli.py
                $<TARGET_FILE:heat2d_material> $<TARGET_FILE:heat2d_material_omp>)
            set_tests_properties(material_omp_cli PROPERTIES PROCESSORS 4 TIMEOUT 90
                ENVIRONMENT "OMP_NUM_THREADS=4;OMP_DYNAMIC=false")
        endif()
    endif()
endif()

if(HEAT2D_MPI)
    target_sources(diffusion_mixed_mpi PRIVATE src/material_mpi.cpp)
    add_executable(heat2d_material_mpi src/material_cli.cpp)
    target_compile_definitions(heat2d_material_mpi PRIVATE HEAT2D_MATERIAL_MPI)
    target_link_libraries(heat2d_material_mpi PRIVATE diffusion_mixed_mpi)
    if(BUILD_TESTING)
        add_executable(material_wall_rows tests/material_wall_rows.cpp)
        target_link_libraries(material_wall_rows PRIVATE diffusion)
        add_test(NAME material_wall_rows COMMAND material_wall_rows)
        add_executable(material_mpi_tests tests/material_parallel.cpp)
        target_compile_definitions(material_mpi_tests PRIVATE HEAT2D_MATERIAL_MPI)
        target_link_libraries(material_mpi_tests PRIVATE diffusion_mixed_mpi)
        foreach(p RANGE 1 5)
            add_test(NAME material_mpi_${p} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${p}
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:material_mpi_tests> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(material_mpi_${p} PROPERTIES PROCESSORS ${p} TIMEOUT 90)
        endforeach()
        foreach(policy batch compact both wall reuse wall-reuse operator)
            foreach(p 1 2 3 4 5)
                add_test(NAME material_mpi_${policy}_${p} COMMAND ${MPIEXEC_EXECUTABLE}
                    ${MPIEXEC_NUMPROC_FLAG} ${p} ${MPIEXEC_PREFLAGS} $<TARGET_FILE:material_mpi_tests>
                    ${MPIEXEC_POSTFLAGS} --policy ${policy})
                set_tests_properties(material_mpi_${policy}_${p} PROPERTIES PROCESSORS ${p} TIMEOUT 90)
            endforeach()
        endforeach()
        if(Python3_Interpreter_FOUND)
            add_test(NAME material_mpi_cli COMMAND ${Python3_EXECUTABLE} -B
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/material_parallel_cli.py
                $<TARGET_FILE:heat2d_material> ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:heat2d_material_mpi> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(material_mpi_cli PROPERTIES PROCESSORS 3 TIMEOUT 90)
        endif()
    endif()
endif()

if(HEAT2D_OPENMP AND HEAT2D_MPI AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
    if(BUILD_TESTING AND Python3_Interpreter_FOUND)
        add_test(NAME material_operator_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/material_operator_records.py)
        add_test(NAME material_wall_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/material_wall_records.py)
        add_test(NAME material_reduce_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/material_reduce_records.py)
        add_test(NAME material_parallel_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/material_parallel_records.py)
    endif()
    add_executable(material_bench tools/material_bench.cpp)
    target_link_libraries(material_bench PRIVATE diffusion_omp diffusion_mixed_mpi)
endif()
