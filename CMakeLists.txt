cmake_minimum_required(VERSION 3.16)
file(STRINGS talus/_version.py _version REGEX "^__version__")
string(REGEX REPLACE ".*\"(.*)\".*" "\\1" _version "${_version}")
project(talus VERSION ${_version} LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
find_package(MPI REQUIRED COMPONENTS CXX)
find_package(OpenSSL REQUIRED COMPONENTS Crypto)
find_package(Threads REQUIRED)
add_library(talus_pcg INTERFACE)
# Unmodified upstream headers pinned in third_party/pcg-cpp/UPSTREAM.md.
target_include_directories(talus_pcg SYSTEM INTERFACE third_party/pcg-cpp/include)
option(TALUS_OPENMP "Parallelize local particle and element kernels with OpenMP" ON)
if(TALUS_OPENMP)
  find_package(OpenMP REQUIRED COMPONENTS CXX)
endif()
find_package(PkgConfig REQUIRED)
set(PETSC_DIR "$ENV{PETSC_DIR}" CACHE PATH "Custom PETSc source tree or installation prefix")
set(PETSC_ARCH "$ENV{PETSC_ARCH}" CACHE STRING "PETSc architecture within PETSC_DIR (source builds)")
set(PETSC_PKGCONFIG_DIR "" CACHE PATH "Directory containing a custom PETSc.pc")
if(PETSC_PKGCONFIG_DIR)
  set(_petsc_pc_dir "${PETSC_PKGCONFIG_DIR}")
elseif(PETSC_DIR)
  if(PETSC_ARCH)
    set(_petsc_pc_dir "${PETSC_DIR}/${PETSC_ARCH}/lib/pkgconfig")
  else()
    set(_petsc_pc_dir "${PETSC_DIR}/lib/pkgconfig")
  endif()
endif()
if(DEFINED _petsc_pc_dir)
  if(NOT EXISTS "${_petsc_pc_dir}/PETSc.pc")
    message(FATAL_ERROR "Custom PETSc.pc not found in ${_petsc_pc_dir}")
  endif()
  set(ENV{PKG_CONFIG_PATH} "${_petsc_pc_dir}:$ENV{PKG_CONFIG_PATH}")
endif()
# Explicit PETSc includes must precede site-module CPATH. Imported -isystem
# includes otherwise follow CPATH and can mix debug headers with release libs.
set(CMAKE_NO_SYSTEM_FROM_IMPORTED ON)
set(HDF5_PREFER_PARALLEL TRUE)
find_package(HDF5 1.10 REQUIRED COMPONENTS C)
if(NOT HDF5_IS_PARALLEL)
  message(FATAL_ERROR "talus requires a parallel HDF5 build")
endif()
pkg_check_modules(PETSC REQUIRED IMPORTED_TARGET PETSc>=3.22)
message(STATUS "PETSc ${PETSC_VERSION}: include=${PETSC_INCLUDE_DIRS}; lib=${PETSC_LIBRARY_DIRS}")
option(TALUS_XHOST "Intel -xHost optimization for the build host CPU (nonportable)" OFF)
add_library(talus_core
  src/averages.cpp
  src/balance.cpp
  src/case.cpp
  src/case_builtin.cpp
  src/case_mesh.cpp
  src/core_waker.cpp
  src/data_export.cpp
  src/distributed_mesh.cpp
  src/exterior.cpp
  src/field.cpp
  src/flight_exchange.cpp
  src/free_space.cpp
  src/log_files.cpp
  src/memory_policy.cpp
  src/mesh.cpp
  src/models.cpp
  src/multigrid.cpp
  src/node_solver.cpp
  src/node_team.cpp
  src/options.cpp
  src/outer_sheath.cpp
  src/output.cpp
  src/particle_kernels.cpp
  src/particle_store.cpp
  src/particles.cpp
  src/reservoir.cpp
  src/row_exchange.cpp
  src/shadow.cpp
  src/slab_geometry.cpp
  src/sources.cpp
  src/sparse_kernels.cpp
  src/state_file.cpp
  src/state_io.cpp
  src/surface.cpp
  src/weights.cpp
  src/xdmf.cpp)
target_include_directories(talus_core PUBLIC include ${HDF5_INCLUDE_DIRS})
target_include_directories(talus_core SYSTEM PRIVATE third_party/tomlplusplus)
target_link_libraries(talus_core PUBLIC OpenSSL::Crypto Threads::Threads MPI::MPI_CXX PkgConfig::PETSC
  ${HDF5_LIBRARIES} talus_pcg)
if(TALUS_OPENMP)
  target_link_libraries(talus_core PUBLIC OpenMP::OpenMP_CXX)
endif()
# The outer sheath coupling links the Fortran library sheath-model. Without it the
# program is complete except for the [sheath] settings, which then stop with an error.
set(TALUS_SHEATH_MODEL "" CACHE PATH "Source tree of sheath-model v0.15 for the outer sheath coupling (empty: build without it)")
if(TALUS_SHEATH_MODEL)
  if(NOT EXISTS "${TALUS_SHEATH_MODEL}/fpm.toml" OR NOT EXISTS "${TALUS_SHEATH_MODEL}/src/sheath_model.f90")
    message(FATAL_ERROR "TALUS_SHEATH_MODEL is not a sheath-model source tree: ${TALUS_SHEATH_MODEL}")
  endif()
  file(STRINGS "${TALUS_SHEATH_MODEL}/fpm.toml" _sheath_version REGEX "^version *=")
  string(REGEX REPLACE ".*\"(.*)\".*" "\\1" _sheath_version "${_sheath_version}")
  if(NOT _sheath_version MATCHES "^0\\.15\\.")
    message(FATAL_ERROR "The outer sheath coupling is written for sheath-model 0.15.x, found ${_sheath_version} in ${TALUS_SHEATH_MODEL}")
  endif()
  message(STATUS "sheath-model ${_sheath_version}: ${TALUS_SHEATH_MODEL}")
  enable_language(Fortran)
  if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    # The C++ driver links. The GCC that the Fortran driver found may be older than its own, and
    # would supply an older libstdc++.
    list(FILTER CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES EXCLUDE REGEX "/lib/gcc/")
  endif()
  file(GLOB _sheath_sources CONFIGURE_DEPENDS "${TALUS_SHEATH_MODEL}/src/*.f90" "${TALUS_SHEATH_MODEL}/src/internal/*.f90")
  add_library(talus_sheath STATIC ${_sheath_sources} src/sheath_bridge.f90)
  set_target_properties(talus_sheath PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/sheath_modules")
  target_include_directories(talus_sheath PRIVATE "${TALUS_SHEATH_MODEL}/src/internal")
  if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    target_compile_options(talus_sheath PRIVATE -fp-model=precise)
  endif()
  target_link_libraries(talus_core PUBLIC talus_sheath)
  target_compile_definitions(talus_core PRIVATE TALUS_SHEATH_MODEL_VERSION="${_sheath_version}")
endif()
# [export] sends data of a running simulation to other programs through the C library CoToCoA. Without it
# the program is complete except for that table, which then stops with an error.
set(TALUS_COTOCOA "" CACHE PATH "Source tree of CoToCoA for [export] (empty: build without it)")
if(TALUS_COTOCOA)
  set(_cotocoa_has "")
  if(EXISTS "${TALUS_COTOCOA}/include/cotocoa.h")
    file(STRINGS "${TALUS_COTOCOA}/include/cotocoa.h" _cotocoa_has REGEX "cotocoa_input_range")
  endif()
  if(NOT _cotocoa_has)
    message(FATAL_ERROR "TALUS_COTOCOA is not a source tree of CoToCoA with cotocoa_input_range: ${TALUS_COTOCOA}")
  endif()
  message(STATUS "CoToCoA: ${TALUS_COTOCOA}")
  find_package(MPI REQUIRED COMPONENTS C)
  file(GLOB _cotocoa_sources CONFIGURE_DEPENDS "${TALUS_COTOCOA}/src/cotocoa*.c")
  add_library(talus_cotocoa STATIC ${_cotocoa_sources})
  target_compile_features(talus_cotocoa PRIVATE c_std_11)
  target_include_directories(talus_cotocoa SYSTEM PUBLIC "${TALUS_COTOCOA}/include")
  target_link_libraries(talus_cotocoa PUBLIC MPI::MPI_C Threads::Threads m)
  if(CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
    target_compile_options(talus_cotocoa PRIVATE -fp-model=precise)
  endif()
  target_link_libraries(talus_core PRIVATE talus_cotocoa)
  target_compile_definitions(talus_core PRIVATE TALUS_WITH_COTOCOA)
endif()
target_compile_options(talus_core PRIVATE -Wall -Wextra -Wpedantic)
add_executable(talus
  src/main.cpp
  src/run_options.cpp
  src/run_report.cpp
  src/simulation.cpp
  src/verification_modes.cpp
  src/averages_verification.cpp
  src/boundary_verification.cpp
  src/case_verification.cpp
  src/conduction_verification.cpp
  src/external_verification.cpp
  src/defect_verification.cpp
  src/extension_verification.cpp
  src/floating_verification.cpp
  src/hybrid_verification.cpp
  src/io_verification.cpp
  src/observable_verification.cpp
  src/physics_verification.cpp
  src/reservoir_verification.cpp
  src/shadow_verification.cpp
  src/sheath_verification.cpp
  src/verification.cpp
  src/weight_verification.cpp)
target_link_libraries(talus PRIVATE talus_core)
target_include_directories(talus SYSTEM PRIVATE third_party/tomlplusplus)
target_compile_definitions(talus PRIVATE TALUS_VERSION="${PROJECT_VERSION}")
add_executable(talus-case src/case_tool.cpp)
target_link_libraries(talus-case PRIVATE talus_core)
target_compile_options(talus PRIVATE -Wall -Wextra -Wpedantic)
if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  # icpx otherwise assumes finite inputs even without an explicit -ffast-math.
  target_compile_options(talus_core PRIVATE -fp-model=precise)
  target_compile_options(talus PRIVATE -fp-model=precise)
endif()
# The vector kernels and the scalar code, or a kick on its own and one on the way, must round alike: no
# multiplication is merged with an addition, on whatever processor (after -fp-model, which sets this too).
if(CMAKE_CXX_COMPILER_ID MATCHES "IntelLLVM|Clang|GNU")
  target_compile_options(talus_core PUBLIC -ffp-contract=off)
endif()
# The loop vectorizer has to leave the kernels alone: icpx 2023.2 turned their row loads into gathers, at half the speed.
set(_kernels src/particle_kernels.cpp src/sparse_kernels.cpp)
if(CMAKE_CXX_COMPILER_ID MATCHES "IntelLLVM|Clang")
  set_source_files_properties(${_kernels} PROPERTIES COMPILE_OPTIONS "-fno-vectorize;-fno-slp-vectorize")
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  set_source_files_properties(${_kernels} PROPERTIES COMPILE_OPTIONS "-fno-tree-vectorize")
endif()
if(TALUS_XHOST)
  if(NOT CMAKE_CXX_COMPILER_ID MATCHES "^Intel")
    message(FATAL_ERROR "TALUS_XHOST requires an Intel C++ compiler")
  endif()
  target_compile_options(talus_core PRIVATE -xHost)
  target_compile_options(talus PRIVATE -xHost)
endif()
enable_testing()
find_package(Python3 REQUIRED COMPONENTS Interpreter)
set(TALUS_PYTHON_FIXTURES "$ENV{TALUS_FIXTURES}" CACHE PATH "V1 solver fixtures for all 25 Python tests")
# run_check is a launcher/controller, never a second MPI runtime. On KUDPC it
# submits exactly one sbatch+srun job per test; ordinary CTest uses FindMPI.
function(ps_check name ranks threads mpi)
  set(_mpi)
  if(mpi)
    set(_mpi --mpi --mpiexec "${MPIEXEC_EXECUTABLE}")
  endif()
  add_test(NAME ${name} COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/run_check.py"
    --ranks ${ranks} --threads ${threads} --workdir "${CMAKE_BINARY_DIR}/checks/${name}"
    ${_mpi} -- ${ARGN})
  math(EXPR _processors "${ranks} * ${threads}")
  set_tests_properties(${name} PROPERTIES LABELS "fast" PROCESSORS ${_processors}
    ENVIRONMENT "PYTHONPATH=${CMAKE_SOURCE_DIR}:$ENV{PYTHONPATH};TALUS_FIXTURES=${TALUS_PYTHON_FIXTURES};TALUS_CASE_TOOL=$<TARGET_FILE:talus-case>")
endfunction()
add_executable(floating_benchmark EXCLUDE_FROM_ALL tests/floating_benchmark.cpp src/floating_verification.cpp)
target_link_libraries(floating_benchmark PRIVATE talus_core)
add_executable(particle_benchmark EXCLUDE_FROM_ALL tests/particle_benchmark.cpp)
target_link_libraries(particle_benchmark PRIVATE talus_core)
add_executable(shadow_benchmark EXCLUDE_FROM_ALL tests/shadow_benchmark.cpp)
target_link_libraries(shadow_benchmark PRIVATE talus_core)
add_executable(averages_benchmark EXCLUDE_FROM_ALL tests/averages_benchmark.cpp)
target_link_libraries(averages_benchmark PRIVATE talus_core)
add_executable(peak_rss_test tests/peak_rss_test.cpp)
target_link_libraries(peak_rss_test PRIVATE talus_core)
ps_check(peak_rss_test 1 1 FALSE $<TARGET_FILE:peak_rss_test>)
if(CMAKE_CXX_COMPILER_ID MATCHES "IntelLLVM|GNU|Clang")
  add_executable(peak_rss_o2_test tests/peak_rss_test.cpp)
  target_compile_options(peak_rss_o2_test PRIVATE -O2)
  target_link_libraries(peak_rss_o2_test PRIVATE talus_core)
  ps_check(peak_rss_o2_test 1 1 FALSE $<TARGET_FILE:peak_rss_o2_test>)
endif()
add_executable(log_files_test tests/log_files_test.cpp)
target_link_libraries(log_files_test PRIVATE talus_core)
ps_check(log_files_test 1 1 FALSE $<TARGET_FILE:log_files_test>)
add_executable(node_solver_test tests/node_solver_test.cpp)
target_link_libraries(node_solver_test PRIVATE talus_core)
add_executable(exchange_test tests/exchange_test.cpp)
target_link_libraries(exchange_test PRIVATE talus_core)
foreach(ranks 1 2 4 7)
  ps_check(node_solver_rank${ranks} ${ranks} 1 TRUE $<TARGET_FILE:node_solver_test>)
  ps_check(exchange_rank${ranks} ${ranks} 1 TRUE $<TARGET_FILE:exchange_test>)
endforeach()
# As if the ranks were on two nodes.
ps_check(node_solver_nodes 4 1 TRUE $<TARGET_FILE:node_solver_test>)
ps_check(verification_nodes 4 1 TRUE $<TARGET_FILE:talus> -verify)
ps_check(conduction_nodes 4 1 TRUE $<TARGET_FILE:talus> -verify_conduction)
set_property(TEST node_solver_nodes verification_nodes conduction_nodes APPEND PROPERTY ENVIRONMENT "TALUS_RANKS_PER_NODE=2")
# Explicit two-rank stress harness; never allocate millions of records in CTest.
add_executable(particle_transfer_test EXCLUDE_FROM_ALL tests/particle_transfer_test.cpp)
target_link_libraries(particle_transfer_test PRIVATE talus_core)
add_executable(numeric_guard_test tests/numeric_guard_test.cpp)
target_include_directories(numeric_guard_test PRIVATE include)
if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  target_compile_options(numeric_guard_test PRIVATE -fp-model=fast)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(numeric_guard_test PRIVATE -ffast-math)
endif()
ps_check(numeric_guard_test 1 1 FALSE $<TARGET_FILE:numeric_guard_test>)
add_executable(pcg_random_test tests/random_test.cpp)
add_executable(pcg_random_portable_test tests/random_test.cpp)
target_compile_definitions(pcg_random_portable_test PRIVATE PCG_FORCE_EMULATED_128BIT_MATH=1)
foreach(pcg_test pcg_random_test pcg_random_portable_test)
  target_include_directories(${pcg_test} PRIVATE include)
  target_link_libraries(${pcg_test} PRIVATE talus_pcg)
  if(TALUS_OPENMP)
    target_link_libraries(${pcg_test} PRIVATE OpenMP::OpenMP_CXX)
  endif()
  ps_check(${pcg_test} 1 1 FALSE $<TARGET_FILE:${pcg_test}>)
endforeach()
add_executable(pcg64_upstream_test third_party/pcg-cpp/test-high/check-pcg64.cpp)
target_link_libraries(pcg64_upstream_test PRIVATE talus_pcg)
ps_check(verification_serial 1 1 TRUE $<TARGET_FILE:talus> -verify)
ps_check(verification_mpi2 2 1 TRUE $<TARGET_FILE:talus> -verify)
ps_check(verification_mpi4 4 1 TRUE $<TARGET_FILE:talus> -verify)
ps_check(physics_analytic 1 1 TRUE $<TARGET_FILE:talus> -verify_physics)
ps_check(extensions_serial 1 1 TRUE $<TARGET_FILE:talus> -verify_extensions)
ps_check(extensions_mpi4 4 1 TRUE $<TARGET_FILE:talus> -verify_extensions)
ps_check(floating_mpi4 4 1 TRUE $<TARGET_FILE:talus> -verify_floating)
ps_check(conduction_serial 1 1 TRUE $<TARGET_FILE:talus> -verify_conduction)
ps_check(conduction_mpi4 4 1 TRUE $<TARGET_FILE:talus> -verify_conduction)
ps_check(external_serial 1 1 TRUE $<TARGET_FILE:talus> -verify_external)
ps_check(external_mpi4 4 1 TRUE $<TARGET_FILE:talus> -verify_external)
# On several ranks PETSc solves only on request.
ps_check(conduction_petsc_mpi2 2 1 TRUE $<TARGET_FILE:talus> -verify_conduction -shared_memory_solver false)
ps_check(hybrid_mpi2_omp4 2 4 TRUE $<TARGET_FILE:talus> -verify_hybrid)
ps_check(defects_mpi2_omp4 2 4 TRUE $<TARGET_FILE:talus> -verify_defects)
ps_check(io_mpi4 4 1 TRUE $<TARGET_FILE:talus> -verify_io)
ps_check(weights_mpi2_omp4 2 4 TRUE $<TARGET_FILE:talus> -verify_weights)
if(TALUS_SHEATH_MODEL)
  ps_check(sheath_serial 1 1 TRUE $<TARGET_FILE:talus> -verify_sheath)
  ps_check(sheath_mpi4 4 1 TRUE $<TARGET_FILE:talus> -verify_sheath)
endif()
ps_check(averages_serial 1 1 TRUE $<TARGET_FILE:talus> -verify_averages)
ps_check(averages_mpi4 4 1 TRUE $<TARGET_FILE:talus> -verify_averages)
ps_check(averages_python 1 1 FALSE "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/python/test_averages.py"
  --fixture "${CMAKE_BINARY_DIR}/checks/averages_serial/runs/averages/fixture.h5"
  --parallel "${CMAKE_BINARY_DIR}/checks/averages_mpi4/runs/averages/fixture.h5")
set_tests_properties(averages_python PROPERTIES DEPENDS "averages_serial;averages_mpi4")
# A whole run from its case file: units, the values of a part, the step, the charging factor and repartitions.
ps_check(leaky_ground 2 1 TRUE $<TARGET_FILE:talus> -case "${CMAKE_SOURCE_DIR}/cases/leaky_ground.toml"
  -balance_every 20 -balance_measured false -balance_threshold 1 -balance_min_improvement 0 -output run)
ps_check(leaky_ground_python 1 1 FALSE "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/python/check_leaky_ground.py"
  "${CMAKE_SOURCE_DIR}/cases/leaky_ground.toml" "${CMAKE_BINARY_DIR}/checks/leaky_ground/run")
set_tests_properties(leaky_ground_python PROPERTIES DEPENDS leaky_ground)
ps_check(python_package 1 1 FALSE "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/run_python_checks.py")
foreach(kind geometry terrain shapes field_error sheath_reservoir)
  ps_check(python_${kind} 1 1 FALSE "${Python3_EXECUTABLE}" -m unittest discover
    -s "${CMAKE_SOURCE_DIR}/tests" -p "test_${kind}.py" -v)
endforeach()
ps_check(command_line 2 1 FALSE "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/command_line.py"
  --talus $<TARGET_FILE:talus> --mpiexec "${MPIEXEC_EXECUTABLE}")
# The program itself, over combinations of features: a restart, the scalar code, threads and ranks must agree.
ps_check(feature_matrix 4 1 FALSE "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/feature_matrix.py"
  --talus $<TARGET_FILE:talus> --mpiexec "${MPIEXEC_EXECUTABLE}" --jobs 3)
ps_check(feature_matrix_mpi 4 1 FALSE "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/feature_matrix.py"
  --talus $<TARGET_FILE:talus> --mpiexec "${MPIEXEC_EXECUTABLE}" --checks --ranks 2 4)
if(TALUS_COTOCOA)
  add_executable(export_receiver tests/export_receiver.c)
  target_link_libraries(export_receiver PRIVATE talus_cotocoa)
  ps_check(data_export 8 2 FALSE "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/data_export.py"
    --talus $<TARGET_FILE:talus> --receiver $<TARGET_FILE:export_receiver> --mpiexec "${MPIEXEC_EXECUTABLE}")
endif()
add_executable(closed_loop_benchmark tests/closed_loop_benchmark.cpp src/floating_verification.cpp)
target_link_libraries(closed_loop_benchmark PRIVATE talus_core)
if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  target_compile_options(closed_loop_benchmark PRIVATE -fp-model=precise)
endif()
ps_check(closed_loop_sheath 4 1 TRUE $<TARGET_FILE:closed_loop_benchmark>)
ps_check(closed_loop_sphere 4 1 TRUE $<TARGET_FILE:closed_loop_benchmark> -sphere)
set_tests_properties(closed_loop_sheath closed_loop_sphere PROPERTIES LABELS "slow")
install(TARGETS talus talus-case RUNTIME DESTINATION bin)
install(FILES third_party/pcg-cpp/LICENSE-APACHE.txt third_party/pcg-cpp/LICENSE-MIT.txt
  third_party/pcg-cpp/LICENSE.spdx third_party/pcg-cpp/UPSTREAM.md
  DESTINATION share/doc/talus/third_party/pcg-cpp)

install(FILES third_party/tomlplusplus/LICENSE third_party/tomlplusplus/UPSTREAM.md DESTINATION share/doc/talus/third_party/tomlplusplus)

ps_check(case_reader 1 1 TRUE $<TARGET_FILE:talus> -verify_case)
ps_check(case_python 1 1 FALSE "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_cases.py" --tool $<TARGET_FILE:talus-case>)
ps_check(builtin_geometry 1 1 FALSE "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_builtin.py")
add_executable(builtin_benchmark EXCLUDE_FROM_ALL tests/builtin_benchmark.cpp)
target_link_libraries(builtin_benchmark PRIVATE talus_core)
add_executable(builtin_rank_test tests/builtin_rank_test.cpp)
target_link_libraries(builtin_rank_test PRIVATE talus_core)
target_include_directories(builtin_rank_test PRIVATE src)
target_include_directories(builtin_rank_test SYSTEM PRIVATE third_party/tomlplusplus)
foreach(ranks 1 2 4)
  ps_check(builtin_rank${ranks} ${ranks} 1 TRUE $<TARGET_FILE:builtin_rank_test>)
endforeach()
