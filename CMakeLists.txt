cmake_minimum_required(VERSION 3.22)
project(Heat2D VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_EXTENSIONS OFF)
add_library(grid src/grid.cpp src/field.cpp)
target_include_directories(grid PUBLIC include)
target_compile_features(grid PUBLIC cxx_std_17)

add_executable(heat2d src/main.cpp)
target_link_libraries(heat2d PRIVATE grid)

option(HEAT2D_MPI "Build MPI solver and tests" OFF)
option(HEAT2D_OPENMP "Build OpenMP solver and tests" OFF)
option(HEAT2D_SIMD "Build the optional x86-64 SIMD comparison suite" OFF)
option(HEAT2D_REQUIRE_PYTHON_TESTS "Fail if Python regression tests cannot be registered" OFF)

include(CTest)
if(BUILD_TESTING)
    add_executable(grid_tests tests/grid_tests.cpp)
    target_link_libraries(grid_tests PRIVATE grid)
    add_test(NAME grid_index COMMAND grid_tests)
    add_executable(field_tests tests/field_tests.cpp)
    target_link_libraries(field_tests PRIVATE grid)
    add_test(NAME field_buffers COMMAND field_tests)
endif()

add_library(diffusion src/solver.cpp src/blocked.cpp src/neumann.cpp src/robin.cpp src/mixed.cpp
                      src/nonuniform.cpp src/material.cpp src/implicit_system.cpp src/implicit.cpp)
target_link_libraries(diffusion PUBLIC grid)
add_executable(heat2d_material src/material_cli.cpp)
target_link_libraries(heat2d_material PRIVATE diffusion)
add_executable(heat2d_accuracy tools/accuracy_bench.cpp)
target_link_libraries(heat2d_accuracy PRIVATE diffusion)
add_executable(heat2d_direction tools/direction_bench.cpp)
target_link_libraries(heat2d_direction PRIVATE diffusion)
add_executable(heat2d_nonuniform src/nonuniform_cli.cpp)
target_link_libraries(heat2d_nonuniform PRIVATE diffusion)
add_executable(heat2d_mixed src/mixed_cli.cpp)
target_link_libraries(heat2d_mixed PRIVATE diffusion)
add_executable(heat2d_robin src/robin_cli.cpp)
target_link_libraries(heat2d_robin PRIVATE diffusion)
add_executable(heat2d_neumann src/neumann_cli.cpp)
target_link_libraries(heat2d_neumann PRIVATE diffusion)
add_executable(heat2d_solve src/solve.cpp)
target_link_libraries(heat2d_solve PRIVATE diffusion)

if(BUILD_TESTING)
    add_executable(solver_tests tests/solver_tests.cpp)
    target_link_libraries(solver_tests PRIVATE diffusion)
    add_test(NAME serial_pulse_and_stability COMMAND solver_tests)
    add_test(NAME serial_convergence COMMAND heat2d_solve verify)
    add_executable(material_tests tests/material_tests.cpp)
    target_link_libraries(material_tests PRIVATE diffusion)
    add_test(NAME material_fields COMMAND material_tests)
    add_executable(material_balance tests/material_balance.cpp)
    target_link_libraries(material_balance PRIVATE diffusion)
    add_test(NAME material_balance COMMAND material_balance)
    add_executable(implicit_tests tests/implicit_tests.cpp)
    target_link_libraries(implicit_tests PRIVATE diffusion)
    add_test(NAME implicit_fields COMMAND implicit_tests)
    add_test(NAME implicit_balance COMMAND material_balance implicit)
    add_test(NAME implicit_balance_none COMMAND material_balance implicit none)
    add_test(NAME implicit_balance_line COMMAND material_balance implicit line-x)
    add_test(NAME implicit_balance_vertical COMMAND material_balance implicit line-y)
    foreach(pc line-add line-xyx line-yxy block-xy block-auto block-var adaptive adaptive-v1 sweep-cost sweep-geometry sweep-transient)
        add_test(NAME implicit_balance_${pc} COMMAND material_balance implicit ${pc})
    endforeach()
    add_executable(selector_tests tests/selector_tests.cpp)
    target_link_libraries(selector_tests PRIVATE diffusion)
    add_test(NAME implicit_selector COMMAND selector_tests)
    add_executable(variable_tile_tests tests/variable_tile_tests.cpp)
    target_link_libraries(variable_tile_tests PRIVATE diffusion)
    add_test(NAME implicit_variable_inverse COMMAND variable_tile_tests)
    add_executable(adaptive_tile_tests tests/adaptive_tile_tests.cpp)
    target_link_libraries(adaptive_tile_tests PRIVATE diffusion)
    add_test(NAME implicit_auto_inverse COMMAND adaptive_tile_tests)
    add_executable(tile_tests tests/tile_tests.cpp)
    target_link_libraries(tile_tests PRIVATE diffusion)
    add_test(NAME implicit_tile_inverse COMMAND tile_tests)
    add_test(NAME transient_fields COMMAND heat2d_direction transient smooth run-8-19-3 30 30 17 9 40 .003 1e-13 0)
    add_test(NAME transient_mode COMMAND heat2d_direction transient unknown four-chain 32 32 26 16 48 .003 1e-13 0)
    add_test(NAME transient_accuracy COMMAND heat2d_direction transient mix four-chain 32 32 26 16 24 .003 1e-13 0)
    set_tests_properties(transient_mode transient_accuracy PROPERTIES WILL_FAIL TRUE)
    add_test(NAME geometry_fields COMMAND heat2d_direction geometry run-4-9-3 16 16 16 8 8 0.02 1e-13 10)
    add_test(NAME geometry_bounds COMMAND heat2d_direction geometry run-4-14-3 16 16 16 8 8 0.02 1e-13 0)
    add_test(NAME geometry_syntax COMMAND heat2d_direction geometry run-4-9-3x 16 16 16 8 8 0.02 1e-13 0)
    set_tests_properties(geometry_bounds geometry_syntax PROPERTIES WILL_FAIL TRUE)
    add_test(NAME cost_fields COMMAND heat2d_direction cost triple 16 16 16 8 8 0.02 1e-13 10)
    add_test(NAME cost_reject COMMAND heat2d_direction cost triple 16 16 16 8 8 0.02 1e-13 5)
    add_test(NAME cost_no_sweep COMMAND heat2d_direction cost weak-pair 16 16 4 4 8 0.02 1e-13 0)
    set_tests_properties(cost_reject cost_no_sweep PROPERTIES WILL_FAIL TRUE)
    add_test(NAME tune_fields COMMAND heat2d_direction tune weak-pair 12 10 4 4 8 0.02 1e-13 14)
    add_test(NAME tune_reject COMMAND heat2d_direction tune x-extra 12 10 16 16 8 0.02 1e-13 7)
    set_tests_properties(tune_reject PROPERTIES WILL_FAIL TRUE)
    add_test(NAME selector_fields COMMAND heat2d_direction select x-chain 12 10 16 16 8 0.02 1e-13 6)
    add_test(NAME selector_reject COMMAND heat2d_direction select off-pair 12 10 16 16 8 0.02 1e-13 5)
    set_tests_properties(selector_reject PROPERTIES WILL_FAIL TRUE)
    add_test(NAME var_fields COMMAND heat2d_direction var adjacent 12 10 8 16 8 0.02 1e-13 10)
    add_test(NAME var_reject COMMAND heat2d_direction var adjacent 12 10 8 16 8 0.02 1e-13 9)
    set_tests_properties(var_reject PROPERTIES WILL_FAIL TRUE)
    add_test(NAME pair_fields COMMAND heat2d_direction pair cross 12 10 8 16 8 0.02 1e-13 18)
    add_test(NAME pair_reject COMMAND heat2d_direction pair ends 12 10 8 16 8 0.02 1e-13 9)
    set_tests_properties(pair_reject PROPERTIES WILL_FAIL TRUE)
    add_test(NAME dual_fields COMMAND heat2d_direction dual 12 9 4 16 8 0.02 1e-13 8)
    add_test(NAME dual_reject COMMAND heat2d_direction dual 12 9 4 16 8 0.02 1e-13 4)
    set_tests_properties(dual_reject PROPERTIES WILL_FAIL TRUE)
    add_test(NAME direction_fields COMMAND heat2d_direction 12 9 4 16 8 0.02 1e-13 4)
    add_test(NAME direction_reject COMMAND heat2d_direction 12 9 4 16 8 1e-6 1e-13 4)
    set_tests_properties(direction_reject PROPERTIES WILL_FAIL TRUE)
    add_test(NAME accuracy_fields COMMAND heat2d_accuracy 24 16 4 8 0.01 1e-13 4)
    add_test(NAME accuracy_reject COMMAND heat2d_accuracy 24 16 4 7 0.01 1e-13 4)
    set_tests_properties(accuracy_reject PROPERTIES WILL_FAIL TRUE)
    if(HEAT2D_MPI AND HEAT2D_OPENMP)
        # Archived parallel reports use zip(strict=True) and itertools.pairwise.
        find_package(Python3 3.10 REQUIRED COMPONENTS Interpreter)
        find_program(HEAT2D_MPIRUN mpirun REQUIRED)
    elseif(HEAT2D_REQUIRE_PYTHON_TESTS OR HEAT2D_SIMD)
        find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
    else()
        find_package(Python3 3.9 COMPONENTS Interpreter QUIET)
        if(NOT Python3_Interpreter_FOUND)
            message(WARNING "Python 3.9+ not found. Skipping 15 serial Python tests "
                    "and any Python CLI tests for enabled parallel backends. "
                    "Use -DHEAT2D_REQUIRE_PYTHON_TESTS=ON for a strict build.")
        endif()
    endif()
    if(Python3_Interpreter_FOUND)
        add_test(NAME dual_action COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/dual_action.py $<TARGET_FILE:heat2d_material>)
        add_test(NAME transient_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/transient_records.py)
        add_test(NAME geometry_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/geometry_records.py)
        add_test(NAME cost_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/cost_records.py)
        add_test(NAME tune_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/tune_records.py)
        add_test(NAME selector_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/selector_records.py)
        add_test(NAME var_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/var_records.py)
        add_test(NAME pair_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/pair_records.py)
        add_test(NAME dual_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/dual_records.py)
        add_test(NAME direction_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/direction_records.py)
        add_test(NAME accuracy_records COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/accuracy_records.py)
        add_test(NAME implicit_reference COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/implicit_reference.py $<TARGET_FILE:heat2d_material>)
        add_test(NAME implicit_convergence COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/scripts/implicit_study.py --exe $<TARGET_FILE:heat2d_material>)
        add_test(NAME material_convergence COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/scripts/material_study.py --exe $<TARGET_FILE:heat2d_material>)
        add_test(NAME material_cli COMMAND ${Python3_EXECUTABLE} -B
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/material_cli.py $<TARGET_FILE:heat2d_material>)
    endif()
    add_executable(nonuniform_tests tests/nonuniform_tests.cpp)
    target_link_libraries(nonuniform_tests PRIVATE diffusion)
    add_test(NAME nonuniform_fields COMMAND nonuniform_tests)
    add_executable(nonuniform_balance tests/nonuniform_balance.cpp)
    target_link_libraries(nonuniform_balance PRIVATE diffusion)
    add_test(NAME nonuniform_balance COMMAND nonuniform_balance)
    add_test(NAME nonuniform_convergence COMMAND heat2d_nonuniform verify)
    add_test(NAME nonuniform_cold_wall COMMAND heat2d_nonuniform uniform 2 3 0.5 0 1 0.015 100 D:0 N:0 N:0 N:0)
    set_tests_properties(nonuniform_cold_wall PROPERTIES PASS_REGULAR_EXPRESSION "1,0,0[.]375,0,92")
    add_test(NAME nonuniform_reject COMMAND heat2d_nonuniform uniform 2 2 0.9 0 1 0.0625 20 N:0 N:0 N:0 N:0)
    set_tests_properties(nonuniform_reject PROPERTIES WILL_FAIL TRUE)
    add_executable(mixed_tests tests/mixed_tests.cpp)
    target_link_libraries(mixed_tests PRIVATE diffusion)
    add_executable(mixed_balance tests/mixed_balance.cpp)
    target_link_libraries(mixed_balance PRIVATE diffusion)
    add_test(NAME mixed_fields COMMAND mixed_tests)
    add_test(NAME mixed_balance COMMAND mixed_balance)
    add_test(NAME mixed_convergence COMMAND heat2d_mixed verify)
    add_test(NAME mixed_corner COMMAND heat2d_mixed uniform 2 1 0.03125 20 D:40 R:2:0 N:4 R:2:10)
    set_tests_properties(mixed_corner PROPERTIES PASS_REGULAR_EXPRESSION "2,0,15[.]5")
    add_test(NAME mixed_conflict COMMAND heat2d_mixed limit 2 D:20 N:0 D:21 R:3:20)
    add_test(NAME mixed_reject COMMAND heat2d_mixed uniform 2 1 0.04 20 D:40 R:2:0 N:4 R:2:10)
    set_tests_properties(mixed_conflict mixed_reject PROPERTIES WILL_FAIL TRUE)
    add_executable(robin_tests tests/robin_tests.cpp)
    target_link_libraries(robin_tests PRIVATE diffusion)
    add_executable(robin_balance tests/robin_balance.cpp)
    target_link_libraries(robin_balance PRIVATE diffusion)
    add_test(NAME robin_fields COMMAND robin_tests)
    add_test(NAME robin_balance COMMAND robin_balance)
    add_test(NAME robin_convergence COMMAND heat2d_robin verify)
    add_test(NAME robin_uniform COMMAND heat2d_robin uniform 2 1 0.03125 20 2 0 0 0 2 10 0 0)
    set_tests_properties(robin_uniform PROPERTIES PASS_REGULAR_EXPRESSION "0,0,12[.]5")
    add_test(NAME robin_reject COMMAND heat2d_robin uniform 2 1 0.04 20 2 0 0 0 2 10 0 0)
    set_tests_properties(robin_reject PROPERTIES WILL_FAIL TRUE)
    add_executable(neumann_tests tests/neumann_tests.cpp)
    target_link_libraries(neumann_tests PRIVATE diffusion)
    add_test(NAME neumann_fields COMMAND neumann_tests)
    add_test(NAME neumann_convergence COMMAND heat2d_neumann verify)
    add_test(NAME neumann_pulse COMMAND heat2d_neumann pulse 2 1 1 0 0 0)
    set_tests_properties(neumann_pulse PROPERTIES PASS_REGULAR_EXPRESSION "0,1,0.375")
endif()

if(HEAT2D_MPI)
    include(cmake/mpi.cmake)
endif()

if(HEAT2D_OPENMP)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
    add_library(diffusion_omp src/openmp.cpp)
    target_link_libraries(diffusion_omp PUBLIC diffusion OpenMP::OpenMP_CXX)
    add_executable(heat2d_omp src/solve.cpp)
    target_compile_definitions(heat2d_omp PRIVATE HEAT2D_USE_OMP)
    target_link_libraries(heat2d_omp PRIVATE diffusion_omp)

    if(BUILD_TESTING)
        add_executable(omp_tests tests/omp_tests.cpp)
        target_link_libraries(omp_tests PRIVATE diffusion_omp)
        foreach(p 1 2 4 8 16)
            add_test(NAME omp_${p} COMMAND omp_tests)
            set_tests_properties(omp_${p} PROPERTIES
                ENVIRONMENT "OMP_NUM_THREADS=${p};OMP_DYNAMIC=false"
                PROCESSORS ${p} TIMEOUT 60)
        endforeach()
    endif()

    add_executable(heat2d_bench src/bench.cpp)
    target_link_libraries(heat2d_bench PRIVATE diffusion_omp)
    if(BUILD_TESTING)
        add_test(NAME column_equivalence COMMAND heat2d_bench column 13 7 5 1)
    endif()
endif()

include(cmake/mixed.cmake)
include(cmake/nonuniform.cmake)
include(cmake/material.cmake)

if(HEAT2D_MPI AND HEAT2D_OPENMP)
    include(cmake/hybrid.cmake)
endif()

if(BUILD_TESTING AND HEAT2D_MPI AND HEAT2D_OPENMP)
    add_test(NAME nonuniform_hybrid_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/nonuniform_hybrid_records.py)
    add_test(NAME nonuniform_scale_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/nonuniform_records.py)
    add_test(NAME mixed_onset_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_onset_records.py)
    add_test(NAME mixed_handoff_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_handoff_records.py)
    add_test(NAME mixed_arrival_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_arrival_records.py)
    add_test(NAME mixed_split_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_split_records.py)
    add_test(NAME mixed_cut_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_cut_records.py)
    add_test(NAME mixed_factor_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_factor_records.py)
    add_test(NAME mixed_irq_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_irq_records.py)
    add_test(NAME mixed_cpu_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_cpu_records.py)
    add_test(NAME mixed_barrier_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_barrier_records.py)
    add_test(NAME mixed_wave_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_wave_records.py)
    add_test(NAME mixed_pin_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_pin_records.py)
    add_test(NAME mixed_tail_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_tail_records.py)
    add_test(NAME mixed_light_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_light_records.py)
    add_test(NAME mixed_progress_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_progress_records.py)
    add_test(NAME mixed_overlap_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_overlap_records.py)
    add_test(NAME mixed_hybrid_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_hybrid_records.py)
    add_test(NAME mixed_parallel_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/mixed_records.py)
    add_test(NAME cli_reference COMMAND ${Python3_EXECUTABLE}
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli.py ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(cli_reference PROPERTIES PROCESSORS 4 TIMEOUT 120)
    add_test(NAME hybrid_reference COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli.py ${CMAKE_CURRENT_BINARY_DIR} hybrid)
    # 155 mpirun invocations share a single time budget. Isolate the test
    # from other CTest jobs without changing the deadline or the cases.
    set_tests_properties(hybrid_reference PROPERTIES PROCESSORS 6 TIMEOUT 240 RUN_SERIAL TRUE)
    add_test(NAME hybrid_jitter_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/jitter_records.py)
    add_test(NAME hybrid_wave_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/wave_records.py)
    add_test(NAME hybrid_init_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/init_records.py)
    add_test(NAME hybrid_batch_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/batch_records.py)
    add_test(NAME hybrid_warmup_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/warmup_records.py)
    add_test(NAME hybrid_isolation_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/isolation_records.py)
    add_test(NAME hybrid_recovery_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/recovery_records.py)
    add_test(NAME hybrid_position_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/position_records.py)
    add_test(NAME hybrid_front_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/front_records.py)
    add_test(NAME hybrid_cadence_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/cadence_records.py)
    add_test(NAME hybrid_round_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/round_records.py)
    add_test(NAME hybrid_tail_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/tail_records.py)
    add_test(NAME hybrid_budget_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/budget_records.py)
    add_test(NAME hybrid_selection_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/selection_records.py)
    add_test(NAME hybrid_adaptive_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/adaptive_records.py)
    add_test(NAME hybrid_balance_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/balance_records.py)
    add_test(NAME hybrid_diagnostics COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/hybrid_diagnostics.py)
    add_test(NAME hybrid_records COMMAND ${Python3_EXECUTABLE} -B
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/hybrid_records.py)
    add_test(NAME cache_records COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/records.py)
endif()

if(BUILD_TESTING)
    add_executable(blocked_tests tests/blocked_tests.cpp)
    target_link_libraries(blocked_tests PRIVATE diffusion)
    add_test(NAME temporal_blocks COMMAND blocked_tests)
    add_test(NAME blocked_convergence COMMAND heat2d_solve --depth 4 verify)
endif()

if(HEAT2D_OPENMP)
    add_executable(heat2d_compare src/compare.cpp)
    target_link_libraries(heat2d_compare PRIVATE diffusion_omp)
    add_executable(heat2d_triad src/triad.cpp)
    target_compile_features(heat2d_triad PRIVATE cxx_std_17)
    target_link_libraries(heat2d_triad PRIVATE OpenMP::OpenMP_CXX)
    if(BUILD_TESTING)
        add_test(NAME local_convergence COMMAND heat2d_omp --local verify)
        add_test(NAME triad_reference COMMAND heat2d_triad 10003 5 2)
        add_test(NAME compare_serial COMMAND heat2d_compare serial 13 7 2)
        add_test(NAME compare_omp COMMAND heat2d_compare omp 13 7 2)
        set_tests_properties(local_convergence triad_reference compare_omp PROPERTIES
            ENVIRONMENT "OMP_NUM_THREADS=4;OMP_DYNAMIC=false" TIMEOUT 60)
    endif()
endif()

option(HEAT2D_COUNTERS "Build optional Linux perf_event_open probe" OFF)
if(HEAT2D_COUNTERS)
    if(NOT CMAKE_SYSTEM_NAME STREQUAL "Linux")
        message(FATAL_ERROR "HEAT2D_COUNTERS requires Linux")
    endif()
    add_executable(cache_probe tools/cache_probe.cpp)
    target_link_libraries(cache_probe PRIVATE diffusion)
endif()

if(HEAT2D_SIMD)
    include(cmake/simd.cmake)
endif()

if(BUILD_TESTING)
    if(HEAT2D_MPI AND NOT MPIEXEC_EXECUTABLE)
        message(FATAL_ERROR "MPI regression tests require an MPI launcher (MPIEXEC_EXECUTABLE)")
    endif()
    get_property(heat2d_tests DIRECTORY PROPERTY TESTS)
    list(LENGTH heat2d_tests heat2d_test_count)
    message(STATUS "Heat2D registered ${heat2d_test_count} CTest tests")
endif()

# Keep the command-line tools relocatable under a user-selected prefix.
# Tests and experimental drivers stay in the build tree.
set(heat2d_programs heat2d_solve heat2d_neumann heat2d_robin heat2d_mixed
    heat2d_nonuniform heat2d_material)
if(HEAT2D_OPENMP)
    list(APPEND heat2d_programs heat2d_omp heat2d_bench heat2d_mixed_omp
         heat2d_nonuniform_omp heat2d_material_omp)
endif()
if(HEAT2D_MPI)
    list(APPEND heat2d_programs heat2d_mpi heat2d_mixed_mpi heat2d_nonuniform_mpi
         heat2d_material_mpi)
endif()
if(HEAT2D_MPI AND HEAT2D_OPENMP)
    list(APPEND heat2d_programs heat2d_hybrid heat2d_mixed_hybrid heat2d_nonuniform_hybrid)
endif()
install(TARGETS ${heat2d_programs} RUNTIME DESTINATION bin)
install(FILES LICENSE CITATION.cff examples/two_layer.csv DESTINATION share/heat2d)
if(BUILD_SHARED_LIBS)
    set_target_properties(${heat2d_programs} PROPERTIES INSTALL_RPATH "$ORIGIN/../lib/heat2d")
    foreach(lib grid diffusion diffusion_omp diffusion_mixed_mpi diffusion_mixed_hybrid
                diffusion_nonuniform_hybrid simd_kernels)
        if(TARGET ${lib})
            set_target_properties(${lib} PROPERTIES INSTALL_RPATH "$ORIGIN")
            install(TARGETS ${lib} LIBRARY DESTINATION lib/heat2d)
        endif()
    endforeach()
endif()
