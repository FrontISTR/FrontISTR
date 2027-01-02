###############################################################################
# Copyright (c) 2019 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

project(Fistr_Test)

find_program(BASH_PROGRAM bash)

if(WITH_MPI AND "${MPI_C_LIBRARY_VERSION_STRING};${MPI_Fortran_LIBRARY_VERSION_STRING}" MATCHES "Open MPI")
  set_property(DIRECTORY APPEND PROPERTY TEST_INCLUDE_FILES "${CMAKE_CURRENT_SOURCE_DIR}/ctest_env.cmake")
endif()

function(GetProcThreads type np nt)
  if(type STREQUAL "serial")
    set(np 1 PARENT_SCOPE)
    set(nt 1 PARENT_SCOPE)
  elseif(type STREQUAL "openmp")
    set(np 1 PARENT_SCOPE)
    set(nt 2 PARENT_SCOPE)
  elseif(type STREQUAL "mpi")
    set(np 2 PARENT_SCOPE)
    set(nt 1 PARENT_SCOPE)
  elseif(type STREQUAL "hybrid")
    set(np 2 PARENT_SCOPE)
    set(nt 2 PARENT_SCOPE)
  endif()
endfunction(GetProcThreads)

# Get the list of tests in specified directory
function(AppendListTests rootdir list_in TEST_TARGETS)

  set(TMPLIST "${list_in}")
  file(GLOB_RECURSE TEST_ANALYSIS_MESH_FILES RELATIVE ${CMAKE_CURRENT_SOURCE_DIR} "${rootdir}/*.msh" "${rootdir}/*.inp")
  foreach(MESH_FILE ${TEST_ANALYSIS_MESH_FILES})
    get_filename_component(DIR_NAME ${MESH_FILE} DIRECTORY)
    list(APPEND TMPLIST ${DIR_NAME})
  endforeach()
  list(REMOVE_DUPLICATES TMPLIST)

  set(TEST_TARGETS "${TMPLIST}" PARENT_SCOPE)
endfunction(AppendListTests)

# Set the linker of a unit test with a Fortran main program that links hecmw
function(SetFortranMainLinker target)
  # ifx and nvfortran add the C main of a Fortran program only when they link it, and without
  # this a C++ library that hecmw links (Trilinos ML) makes CMake link with the C++ compiler.
  # Fujitsu frt adds its own main, and another comes with the C and C++ runtimes when they were
  # detected with --linkfortran, so the test links with the C++ compiler as fistr1 does. The C++
  # compiler adds the C main of a Fortran program only with --linkfortran.
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "Fujitsu")
    set_target_properties(${target} PROPERTIES LINKER_LANGUAGE "CXX")
    target_link_options(${target} PRIVATE --linkfortran)
  else()
    set_target_properties(${target} PROPERTIES LINKER_LANGUAGE "Fortran")
  endif()
endfunction(SetFortranMainLinker)

set(parallels serial)
IF(WITH_MPI)
  list(APPEND parallels mpi)
endif()
IF(WITH_OPENMP)
  list(APPEND parallels openmp)
endif()
IF(WITH_OPENMP AND WITH_MPI)
  list(APPEND parallels hybrid)
endif()

# A numerical test is decided by its expected.txt alone, so it needs expected.txt and has no reference results.
AppendListTests("numerical/*" "" TEST_TARGETS)
foreach(target ${TEST_TARGETS})
  if(NOT EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${target}/expected.txt)
    message(SEND_ERROR "tests/${target} has no expected.txt (see tests/numerical/README.md)")
  endif()
  file(GLOB reference_results ${CMAKE_CURRENT_SOURCE_DIR}/${target}/*.res.*)
  if(reference_results)
    message(SEND_ERROR "tests/${target} has reference results (see tests/numerical/README.md)")
  endif()
endforeach()

# Each directory under feature/ and numerical/ with a *.msh or *.inp is one test.sh test per mode:
#   name   test_<mode>_<path>
#   label  "<path>,<mode>"      (<path> is relative to tests/)
# feature/with_<library>/ is registered only when WITH_<LIBRARY> is on.
# unit/ registers its own tests.
foreach(parallel IN LISTS parallels)
  GetProcThreads(${parallel} np nt)

  # Get the default list of tests
  set(TEST_TARGETS "")
  AppendListTests("feature/analysis/*" "${TEST_TARGETS}" TEST_TARGETS)
  AppendListTests("feature/lib/*" "${TEST_TARGETS}" TEST_TARGETS)
  AppendListTests("feature/solver/*" "${TEST_TARGETS}" TEST_TARGETS)
  AppendListTests("numerical/*" "${TEST_TARGETS}" TEST_TARGETS)

  # Get the optional list of tests
  if(WITH_MUMPS)
    AppendListTests("feature/with_mumps/*" "${TEST_TARGETS}" TEST_TARGETS)
  endif()
  # Register against the configured build capabilities. MPI modes exercise
  # Cluster PARDISO; single-process modes exercise PARDISO.
  if(WITH_MKL)
    AppendListTests("feature/with_mkl/*" "${TEST_TARGETS}" TEST_TARGETS)
  endif()
  if(WITH_ML)
    AppendListTests("feature/with_ml/*" "${TEST_TARGETS}" TEST_TARGETS)
  endif()
  if(WITH_REFINER)
    AppendListTests("feature/with_refiner/*" "${TEST_TARGETS}" TEST_TARGETS)
  endif()
  # the no-elimination contact path of DIRECTmf runs on a single process only
  if((parallel STREQUAL "mpi") OR (parallel STREQUAL "hybrid"))
    list(REMOVE_ITEM TEST_TARGETS
      "feature/solver/DIRECTmf/contact_slag"
      "feature/solver/DIRECTmf/contact_slag_mpc_pena")
  endif()

  foreach(target ${TEST_TARGETS})
    get_filename_component(LAST_TEST_NAME ${target} NAME)
    if(NOT (${LAST_TEST_NAME} STREQUAL WITH_MPI))
      set(TEST_NAME "test_${parallel}_${target}")
      add_test(NAME ${TEST_NAME}
        COMMAND
          ./test.sh
            -f ${FrontISTR_BINARY_DIR}/fistr1/fistr1
            -e ${hecmw_BINARY_DIR}/tools/hecmw_part1
            -r ${hecmw_BINARY_DIR}/tools/rmerge
            -d ${target}
            -p ${np}
            -t ${nt}
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
      )
      set_tests_properties(
        ${TEST_NAME}
        PROPERTIES
          LABELS ${target},${parallel}
          ENVIRONMENT CTEST_TEST_NAME=${TEST_NAME}
      )
      unset(TEST_NAME)
    endif()
  endforeach()
endforeach()

if(WITH_LAPACK AND NOT WINDOWS)
  add_subdirectory(unit/saamg)
  add_subdirectory(unit/directmf)
endif()
add_subdirectory(unit/las)
add_subdirectory(unit/result)
add_subdirectory(unit/visualizer)

add_subdirectory(unit/api)
add_subdirectory(unit/input)
add_subdirectory(unit/cnt)
add_subdirectory(unit/curing)
add_subdirectory(unit/plasticity)
add_subdirectory(unit/table)
