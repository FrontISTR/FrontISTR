###############################################################################
# Copyright (c) 2019 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

###############################################################
# CMakeLists.txt for FrontISTR
###############################################################
cmake_minimum_required(VERSION 3.13.4)

###############################################################
# Check building mode whether out-of-source builds
###############################################################
if (${CMAKE_SOURCE_DIR} STREQUAL ${CMAKE_BINARY_DIR})
  message(FATAL_ERROR "
*************** ERROR ***************
 Only support for out-of-source building.
 You may need to remove CMakeCache.txt file and CMakeFiles/ directory.
 Please make new directory such as build/ and run cmake in it again.
[example]
 rm CMakeCache.txt; rm -rf CMakeFiles/
 mkdir build/; cd build/
 cmake ..
 make")
endif()

project(FrontISTR Fortran C CXX)
###############################################################
# Includes standard macros
###############################################################
include(FeatureSummary)
include(CMakeDependentOption)
include(CMakeDetermineFortranCompiler)

###############################################################
# Add module path for FindPackage.cmake
###############################################################
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_SOURCE_DIR}/cmake)

###############################################################
# Initialize variable of definitions, link libraries, includes
###############################################################
set(FrontISTR_DEFINITIONS)
set(FrontISTR_LIBRARIES)
set(FrontISTR_INCLUDE_DIRS ${CMAKE_Fortran_MODULE_DIRECTORY} ${PROJECT_BINARY_DIR})

###############################################################
# Build type (RELEASE or DEBUG)
###############################################################
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "RELEASE" CACHE STRING "Build type (RELEASE or DEBUG)" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS RELEASE DEBUG)
endif()
if(CMAKE_BUILD_TYPE MATCHES "DEBUG")
  list(APPEND FrontISTR_DEFINITIONS "DEBUG")
  # Enable debug options
  find_package(Backtrace)
  if(Backtrace_FOUND)
    list(APPEND FrontISTR_LIBRARIES ${Backtrace_LIBRARY})
    list(APPEND FrontISTR_INCLUDE_DIR ${Backtrace_INCLUDE_DIR})
    set(CMAKE_VERBOSE_MAKEFILE ON)
    # GNU Compiler
    if(CMAKE_C_COMPILER_ID MATCHES "GNU")
      set(CMAKE_C_FLAGS_DEBUG
        "${CMAKE_C_FLAGS_DEBUG} -Wall -Wextra")
      set(CMAKE_CXX_FLAGS_DEBUG
        "${CMAKE_CXX_FLAGS_DEBUG} -Wall -Wextra")
      set(CMAKE_Fortran_FLAGS_DEBUG
        "${CMAKE_Fortran_FLAGS_DEBUG} -Wall -Wextra -fbounds-check -fbacktrace")
      if(${DEBUG_EXTRA})
        set(CMAKE_C_FLAGS_DEBUG
          "${CMAKE_C_FLAGS_DEBUG} -fsanitize=address")
        set(CMAKE_CXX_FLAGS_DEBUG
          "${CMAKE_CXX_FLAGS_DEBUG} -fsanitize=address")
        set(CMAKE_Fortran_FLAGS_DEBUG
          "${CMAKE_Fortran_FLAGS_DEBUG} -fsanitize=address")
      endif()
    # Intel Compiler
    elseif(CMAKE_C_COMPILER_ID MATCHES "Intel")
      set(CMAKE_C_FLAGS_DEBUG
        "${CMAKE_C_FLAGS_DEBUG} -Wall -Wbrief -Wcheck")
      set(CMAKE_CXX_FLAGS_DEBUG
        "${CMAKE_CXX_FLAGS_DEBUG} -Wall -Wbrief -Wcheck")
      set(CMAKE_Fortran_FLAGS_DEBUG
        #"${CMAKE_Fortran_FLAGS_DEBUG} -warn all -check all -traceback")
        "${CMAKE_Fortran_FLAGS_DEBUG} -warn nounused -check uninit,bound -traceback")
    endif()
  endif()
elseif (CMAKE_BUILD_TYPE MATCHES "RELEASE")
  list(APPEND FrontISTR_DEFINITIONS "NDEBUG")
endif()

###############################################################
# Version number
###############################################################
#include(GetGitRevisionDescription)
#get_git_head_revision(GIT_REFSPEC GIT_SHA1)
find_package(Git QUIET)
execute_process(COMMAND ${GIT_EXECUTABLE} rev-parse HEAD OUTPUT_VARIABLE GIT_SHA1 OUTPUT_STRIP_TRAILING_WHITESPACE)

file(READ "VERSION" ver)
string(REGEX MATCH "[0-9](.[0-9](.[0-9])?)?" vertxt ${ver})
string(REGEX MATCHALL "[0-9]" verlist "${vertxt}")
list(LENGTH verlist verlength)
set(VERSION_MAJOR 0)
set(VERSION_MINOR 0)
set(VERSION_PATCH 0)
list(GET verlist 0 VERSION_MAJOR)
if(${verlength} GREATER 1)
  list(GET verlist 1 VERSION_MINOR)
endif()
if(${verlength} GREATER 2)
  list(GET verlist 2 VERSION_PATCH)
endif()
#execute_process(COMMAND date "+%Y-%m-%dT%H:%M:%S%z" OUTPUT_VARIABLE BUILD_DATE OUTPUT_STRIP_TRAILING_WHITESPACE)
string(TIMESTAMP BUILD_DATE "%Y-%m-%dT%H:%M:%S%z")
set(GIT_HASH \"${GIT_SHA1}\" CACHE STRING "GIT hash number of FrontISTR")
mark_as_advanced(VERSION_MAJOR VERSION_MINOR VERSION_PATCH BUILD_DATE GIT_HASH)

#############################################
# Architecture and compiler dependent options
#############################################
if(WIN32)
  set(WINDOWS TRUE)
endif()

# NVIDIA Compiler
if(CMAKE_C_COMPILER_ID MATCHES "NVHPC" OR CMAKE_C_COMPILER_ID MATCHES "PGI")
  if(NOT NVHPC_NO_ACC)   # NVHPC_NO_ACC=ON builds a plain CPU binary (no OpenACC/managed) for validation
  set(CMAKE_C_FLAGS
    "${CMAKE_C_FLAGS} -acc -Minfo=accel -gpu=ccnative,mem:managed")
  set(CMAKE_CXX_FLAGS
    "${CMAKE_CXX_FLAGS} -acc -Minfo=accel -gpu=ccnative,mem:managed")
  set(CMAKE_Fortran_FLAGS
    "${CMAKE_Fortran_FLAGS} -acc -Minfo=accel -gpu=ccnative,mem:managed -Mstack_arrays")
  endif()
  # Remove libnvc to prevent GPU detection issues with OpenACC
  # See: https://forums.developer.nvidia.com/t/failed-cuda-device-detection-when-explicitly-linking-libnvc/203225
  # CMake links the implicit libraries of the other languages of a target explicitly, so libnvc
  # is removed from those of every language; linked explicitly, its OpenMP entry points also take
  # the place of those of libnvomp, and parallel regions do not run.
  foreach(lang C CXX Fortran)
    list(REMOVE_ITEM CMAKE_${lang}_IMPLICIT_LINK_LIBRARIES nvc)
  endforeach()
endif()
###############################################################
# Options
###############################################################
# -DWINDOWS          : build on Windows
# -DWITH_TOOLS       : compile tools
# -DWITH_MPI         : for parallel environment with MPI
# -DWITH_OPENMP      : for multi-(core|processor) environment
# -DWITH_REFINER     : compile with REVOCAP_Refiner
# -DWITH_REVOCAP     : compile with REVOCAP_Coupler
# -DWITH_METIS       : compile with METIS graph partitioning package
## -DWITH_PARMETIS    : compile with ParMETIS
# -DWITH_MKL         : compile with MKL PARDISO
# -DWITH_MUMPS       : compile with MUMPS direct solver
# -DWITH_LAPACK      : compile with LAPACK
# -DWITH_ML          : compile with Trilinos multigrid preconditioning package
# -DWITH_DOC         : generate API documents
# -DOLD_RES_FORMAT   : use old style result file( comment and global output disabled)
# -DWITH_NETCDF      : compile with NetCDF (for Exodus II output)
# -DARCH             : target architecture (GENERIC/FX64/SXAT)
# -DUSE_NLC_SBLAS    : compute the matvec with NLC SBLAS (ARCH=SXAT)
# -DUSE_HETERO_SOLVER: compile with the NEC HeteroSolver direct solver (ARCH=SXAT)

###################
# Find external packages
###################
option(WITH_MPI "for parallel environment with MPI" ON)
if(WITH_MPI)
  if(CMAKE_CROSSCOMPILING)
    set(MPI_DETERMINE_LIBRARY_VERSION FALSE)
  elseif(NOT DEFINED MPI_DETERMINE_LIBRARY_VERSION)
    set(MPI_DETERMINE_LIBRARY_VERSION TRUE)
  endif()
  find_package(MPI)
  set(WITH_MPI "${MPI_FOUND}")
  #find_package(Parmetis)
  find_package(Scalapack)
endif()
find_package(OpenMP)
find_package(MKL)
find_package(LAPACK)
find_package(Metis)
find_package(Mumps)
find_package(Refiner)
find_package(Revocap)
# Without COMPONENTS, every link gets all the packages of Trilinos and takes much longer
find_package(Trilinos COMPONENTS ML)
find_package(Doxygen)
find_package(NetCDF)
option(WITH_TOOLS "compile tools" ON)
option(WITH_DOC "Generate API documents." ${WITH_DOC})
option(WINDOWS "build on windows" ${WINDOWS})
option(WITH_OPENMP "for multi-(core|processor) environment" ${OPENMP_FOUND})
option(WITH_MKL "compile with MKL PARDISO" ${MKL_FOUND})
option(WITH_LAPACK "for estimating number of condition" ${LAPACK_FOUND})
option(WITH_METIS "compile with METIS" ${METIS_FOUND})
option(WITH_MUMPS "compile with MUMPS direct solver" ${MUMPS_FOUND})
#option(WITH_PARMETIS "compile with ParMETIS" ${PARMETIS_FOUND})
option(WITH_REFINER "compile with REVOCAP_Refiner" ${REFINER_FOUND})
option(WITH_REVOCAP "compile with REVOCAP_Coupler" ${REVOCAP_FOUND})
option(WITH_ML "compile with Trilinos ML" ${Trilinos_FOUND})
option(OLD_RES_FORMAT "use old style result file" ${OLD_RES_FORMAT})
option(WITH_NETCDF "compile with NetCDF (for Exodus II output)" ${NETCDF_FOUND})
option(DEBUG_EXTRA "enable memory leak check (only for gcc4.9 <)" OFF)
feature_summary(WHAT ALL)

# Provisional solution FOR GCC Fortran 10 compiling error
if (CMAKE_COMPILER_IS_GNUCC AND CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER 10)
  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fallow-argument-mismatch")
endif()

###################
# -DWITH_OPENMP
###################
if(WITH_OPENMP AND OPENMP_FOUND)
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} ${OpenMP_Fortran_FLAGS}")
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_C_FLAGS}")
else()
  set(WITH_OPENMP OFF)
endif()

###################
# -DWITH_MKL
###################
if(WITH_MKL)
  set(BLA_VENDOR "Intel10_64lp")
  if(NOT "${MKL_INCLUDE_PATH}" STREQUAL "/usr/include")
    list(APPEND FrontISTR_INCLUDE_DIRS ${MKL_INCLUDE_PATH})
  endif()
  if(NOT WITH_MUMPS AND MKL_LIBRARIES)
    list(APPEND FrontISTR_LIBRARIES ${MKL_LIBRARIES})
  endif()
  list(APPEND FrontISTR_DEFINITIONS "HECMW_WITH_MKL")
  set(WITH_LAPACK ON)
else()
  set(WITH_MKL OFF)
endif()

###################
# -DWITH_REFINER
###################
if(WITH_REFINER AND REFINER_FOUND)
  list(APPEND FrontISTR_INCLUDE_DIRS ${REFINER_INCLUDE_PATH})
  list(APPEND FrontISTR_DEFINITIONS "HECMW_WITH_REFINER")
  list(APPEND FrontISTR_LIBRARIES ${REFINER_LIBRARIES})
else()
  set(WITH_REFINER OFF)
  set(HECMW_WITH_REFINER OFF)
endif()

###################
# -DWITH_REVOCAP
###################
if(WITH_REVOCAP AND REVOCAP_FOUND)
  list(APPEND FrontISTR_INCLUDE_DIRS ${REVOCAP_INCLUDE_PATH})
else()
  set(WITH_REVOCAP OFF)
endif()

###################
# -DWITH_ML
###################
if(WITH_ML)
  if(Trilinos_FOUND)
    if(Trilinos_VERSION VERSION_LESS 14.0.0)
      list(FIND Trilinos_TPL_LIST MPI trilinos_mpi_index)
      if((trilinos_mpi_index EQUAL -1 AND WITH_MPI) OR (trilinos_mpi_index GREATER -1 AND NOT WITH_MPI))
        message(WARNING "Trilinos found but turned off due to incompatible MPI setting")
        set(WITH_ML OFF)
      else()
        list(APPEND FrontISTR_INCLUDE_DIRS ${Trilinos_INCLUDE_DIRS} ${Trilinos_TPL_INCLUDE_DIRS})
        list(APPEND FrontISTR_DEFINITIONS "HECMW_WITH_ML")
        list(APPEND FrontISTR_LIBRARIES ${Trilinos_LIBRARIES} ${Trilinos_TPL_LIBRARIES})
        set(Trilinos_GENERIC_BLAS_LIBRARIES ${Trilinos_TPL_LIBRARIES})
        list(FILTER Trilinos_GENERIC_BLAS_LIBRARIES INCLUDE REGEX
          "^(.*/)?(-l)?(lib)?(blas|lapack)(\\..*)?$")
        list(REMOVE_DUPLICATES Trilinos_GENERIC_BLAS_LIBRARIES)
      endif()
    else()
      if((NOT ML_ENABLE_MPI AND WITH_MPI) OR (ML_ENABLE_MPI AND NOT WITH_MPI))
        message(WARNING "Trilinos found but turned off due to incompatible MPI setting")
        set(WITH_ML OFF)
      else()
        list(APPEND FrontISTR_INCLUDE_DIRS ${Trilinos_INCLUDE_DIRS})
        list(APPEND FrontISTR_DEFINITIONS "HECMW_WITH_ML")
        list(APPEND FrontISTR_LIBRARIES ${Trilinos_LIBRARIES})
      endif()
    endif()
  else()
    message(WARNING "Trilinos with the ML package not found")
    set(WITH_ML OFF)
  endif()
endif()
mark_as_advanced(Trilinos_DIR)

###################
# -DWITH_MUMPS
###################
if(WITH_MUMPS)
  if(MUMPS_FOUND)
    if(WITH_MPI)
      if((SCALAPACK_FOUND AND LAPACK_FOUND) OR SCALAPACK_MKL)
        list(APPEND FrontISTR_DEFINITIONS "HECMW_WITH_MUMPS")
        if(NOT "${MUMPS_INCLUDE_PATH}" STREQUAL "/usr/include")
          list(APPEND FrontISTR_INCLUDE_DIRS ${MUMPS_INCLUDE_PATH})
        endif()
        list(APPEND FrontISTR_LIBRARIES ${MUMPS_LIBRARIES})
        if(SCALAPACK_LIBRARIES)
          list(APPEND FrontISTR_LIBRARIES ${SCALAPACK_LIBRARIES})
        endif()
        if(LAPACK_LIBRARIES)
          list(APPEND FrontISTR_LIBRARIES ${LAPACK_LIBRARIES})
        endif()
        if(WITH_MKL AND MKL_LIBRARIES)
          list(APPEND FrontISTR_LIBRARIES ${MKL_LIBRARIES})
        endif()
        mark_as_advanced(scalapack_DIR)
      else()
        message(WARNING "MUMPS could not be enabled. Please also install scalapack and lapack.")
        set(WITH_MUMPS OFF)
      endif()
    else()
      list(APPEND FrontISTR_DEFINITIONS "HECMW_WITH_MUMPS")
      if(NOT "${MUMPS_INCLUDE_PATH}" STREQUAL "/usr/include")
        list(APPEND FrontISTR_INCLUDE_DIRS ${MUMPS_INCLUDE_PATH})
      endif()
      list(APPEND FrontISTR_LIBRARIES ${MUMPS_LIBRARIES})
    endif()
  else()
    message(WARNING "MUMPS not found")
    set(WITH_MUMPS OFF)
  endif()
endif()

###################
# -DWITH_PARMETIS
###################
#if(WITH_PARMETIS AND PARMETIS_FOUND)
#  list(APPEND FrontISTR_INCLUDE_DIRS ${PARMETIS_INCLUDE_PATH})
#  list(APPEND FrontISTR_LIBRARIES ${PARMETIS_LIBRARIES})
#endif()

###################
# -DWITH_METIS
###################
if(WITH_METIS AND METIS_FOUND)
  if(NOT "${METIS_INCLUDE_PATH}" STREQUAL "/usr/include")
    list(APPEND FrontISTR_INCLUDE_DIRS ${METIS_INCLUDE_PATH})
  endif()
  list(APPEND FrontISTR_DEFINITIONS "HECMW_WITH_METIS")
  list(APPEND FrontISTR_DEFINITIONS "HECMW_PART_WITH_METIS")
  list(APPEND FrontISTR_LIBRARIES ${METIS_LIBRARIES})
endif()

###################
# -DWITH_LAPACK
###################
if(WITH_LAPACK)
  if(LAPACK_FOUND AND BLAS_FOUND)
    list(APPEND FrontISTR_DEFINITIONS "HECMW_WITH_LAPACK")
    list(APPEND FrontISTR_LIBRARIES ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
    # Trilinos brings the generic libblas/liblapack in front of the BLAS/LAPACK
    # selected here, which binds every library to the generic ones at run time.
    # CMake keeps the last of repeated libraries, so listing them again moves them behind.
    if(Trilinos_GENERIC_BLAS_LIBRARIES)
      list(APPEND FrontISTR_LIBRARIES ${Trilinos_GENERIC_BLAS_LIBRARIES})
    endif()
  else()
    set(WITH_LAPACK OFF)
  endif()
endif()

###################
# -DWITH_NETCDF
###################
if(WITH_NETCDF)
  if(NETCDF_FOUND)
    list(APPEND FrontISTR_DEFINITIONS "WITH_NETCDF")
    if(NOT "${NETCDF_INCLUDE_PATH}" STREQUAL "/usr/include")
      list(APPEND FrontISTR_INCLUDE_DIRS ${NETCDF_INCLUDE_PATH})
    endif()
    list(APPEND FrontISTR_LIBRARIES ${NETCDF_LIBRARIES})
  else()
    message(WARNING "NetCDF not found, Exodus output disabled")
    set(WITH_NETCDF OFF)
  endif()
endif()

###################
# -DOLD_RES_FORMAT
###################
if(OLD_RES_FORMAT)
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -DOLD_RES_FORMAT")
endif()

###################
# -DARCH
###################
# Names the machine this build targets.  It decides which architecture-tuned
# implementations are compiled in -- code written for one machine need not build on
# another -- and which matrix storage format the solver uses unless !SOLVER,
# MATRIXFORMAT= asks for another of the formats this build carries.  It is not guessed
# from the environment or from compiler-defined macros, which cross compilation breaks.
set(ARCH "GENERIC" CACHE STRING "target architecture for tuned implementations (GENERIC/FX64/SXAT)")
set_property(CACHE ARCH PROPERTY STRINGS GENERIC FX64 SXAT)
set(ARCH_VALUES GENERIC FX64 SXAT)
if(NOT ARCH IN_LIST ARCH_VALUES)
  string(REPLACE ";" ", " ARCH_VALUES_TEXT "${ARCH_VALUES}")
  message(FATAL_ERROR "Unknown -DARCH=${ARCH}. Valid values are: ${ARCH_VALUES_TEXT}")
endif()
# Storage format each machine defaults to.  BSR is hecmwST_matrix's own format and is
# what every build falls back to.
if(ARCH STREQUAL "FX64")
  set(ARCH_DEFAULT_FORMAT CSR)
elseif(ARCH STREQUAL "SXAT")
  set(ARCH_DEFAULT_FORMAT SBLAS)
else()
  set(ARCH_DEFAULT_FORMAT BSR)
endif()
# The macros name the Fortran constants of hecmw_matrix_misc, so the numbering
# stays defined in one place.
list(APPEND FrontISTR_DEFINITIONS "HECMW_ARCH_DEFAULT_MATVEC_IMPL=HECMW_MATVEC_IMPL_${ARCH_DEFAULT_FORMAT}")
list(APPEND FrontISTR_DEFINITIONS "HECMW_ARCH_DEFAULT_PRECOND_IMPL=HECMW_PRECOND_IMPL_${ARCH_DEFAULT_FORMAT}")
# The tuned implementations of a machine are compiled in under #ifdef HECMW_ARCH_<ARCH>.
# GENERIC names no machine, so it defines nothing and builds the sources unchanged.
if(NOT ARCH STREQUAL "GENERIC")
  list(APPEND FrontISTR_DEFINITIONS "HECMW_ARCH_${ARCH}")
endif()
# What the #ifdef above brings in, one line each for the summary
set(ARCH_TUNED_ITEMS "")
if(ARCH STREQUAL "FX64")
  list(APPEND ARCH_TUNED_ITEMS "CSR matvec (NDOF=3)")
  list(APPEND ARCH_TUNED_ITEMS "CSR SSOR preconditioner (NDOF=3)")
  list(APPEND ARCH_TUNED_ITEMS "explicit-shape vectors in hecmw_precond_apply")
  list(APPEND ARCH_TUNED_ITEMS "node-weighted METIS partitioning in hecmw_part1")
endif()
# The NEC libraries an SXAT build can use.  Each is asked for by a variable of its own,
# and only an SXAT build may ask.
option(USE_NLC_SBLAS "compute the matvec with NLC SBLAS (ARCH=SXAT)" OFF)
option(USE_HETERO_SOLVER "compile with the NEC HeteroSolver direct solver (ARCH=SXAT)" OFF)
set(ARCH_SXAT_OPTIONS USE_NLC_SBLAS USE_HETERO_SOLVER)
foreach(opt IN LISTS ARCH_SXAT_OPTIONS)
  if(${opt} AND NOT ARCH STREQUAL "SXAT")
    message(FATAL_ERROR "-D${opt}=ON requires -DARCH=SXAT")
  endif()
endforeach()
if(USE_NLC_SBLAS)
  list(APPEND ARCH_TUNED_ITEMS "NLC SBLAS matvec (NDOF=3)")
endif()
if(ARCH STREQUAL "SXAT")
  list(APPEND ARCH_TUNED_ITEMS "loop-exchanged multicolor SSOR preconditioner (NDOF=3)")
  list(APPEND ARCH_TUNED_ITEMS "loop-exchanged multicolor BILU(0) preconditioner (NDOF=3)")
  list(APPEND ARCH_TUNED_ITEMS "buffered output of binary result and VTK files")
endif()
if(USE_HETERO_SOLVER)
  list(APPEND ARCH_TUNED_ITEMS "HeteroSolver direct solver (!SOLVER, METHOD=HeteroSolver)")
endif()
# Libraries an SXAT executable is linked with.  cmake/AuroraToolchain.cmake sets the
# system name Aurora-VE.
if(ARCH STREQUAL "SXAT" AND CMAKE_SYSTEM_NAME MATCHES "Aurora-VE")
  set(CMAKE_EXE_LINKER_FLAGS
    "${CMAKE_EXE_LINKER_FLAGS} -lrt -lheterosolver_mpi_openmp -lsblas_sequential")
endif()

###################
# -DWITH_MPI
###################
if(WITH_MPI AND MPI_Fortran_FOUND AND MPI_CXX_FOUND AND MPI_C_FOUND)
  list(APPEND FrontISTR_INCLUDE_DIRS
    ${MPI_C_INCLUDE_PATH}
    ${MPI_CXX_INCLUDE_PATH}
    ${MPI_Fortran_INCLUDE_PATH})

  list(APPEND FrontISTR_LIBRARIES
    ${MPI_C_LIBRARIES}
    ${MPI_CXX_LIBRARIES}
    ${MPI_Fortran_LIBRARIES})

else()
  set(WITH_MPI OFF)
  set(HECMW_SERIAL ON)
  list(APPEND FrontISTR_DEFINITIONS "HECMW_SERIAL")
endif()
mark_as_advanced(MPI_EXTRA_LIBRARY MPI_LIBRARY)

#############################################
# Architecture and compiler dependent options
#############################################
###################
# -DWINDOWS
###################
if(WINDOWS)
  list(APPEND FrontISTR_DEFINITIONS "_WINDOWS")
  list(APPEND FrontISTR_LIBRARIES "ws2_32")
  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fno-range-check")
endif()


###################
# -DWITH_DOC
###################
if(WITH_DOC)
  if(DOXYGEN_FOUND)
    message(STATUS "Generate API documents. Please type \"make doc\"")
    file(COPY ${CMAKE_SOURCE_DIR}/doc/doxygen/fistr.css DESTINATION ${CMAKE_BINARY_DIR}/doc/)
    file(COPY ${CMAKE_SOURCE_DIR}/doc/doxygen/fistr_logo.png DESTINATION ${CMAKE_BINARY_DIR}/doc/)

    set(doxy_main_page "${CMAKE_SOURCE_DIR}/README.md")
    set(doxyfile_in ${CMAKE_SOURCE_DIR}/doc/doxygen/Doxyfile.in)
    set(doxyfile ${CMAKE_BINARY_DIR}/doc/Doxyfile)
    configure_file(${doxyfile_in} ${doxyfile} @ONLY)

    add_custom_target(doc
      COMMAND ${DOXYGEN_EXECUTABLE} ${doxyfile}
      WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
      COMMENT "Generate API documents."
      VERBATIM
    )
  else()
    message(WARNING "doxygen not found.")
  endif()
endif()

###############################################################################
# Print STATUS
###############################################################################
message(STATUS
  "Build FrontISTR for ${CMAKE_SYSTEM_NAME}-${CMAKE_SYSTEM_PROCESSOR}-${CMAKE_SYSTEM_VERSION}")
message(STATUS "BUILD Type\t\t: ${CMAKE_BUILD_TYPE}")
message(STATUS "C compiler\t\t: ${CMAKE_C_COMPILER}")
message(STATUS "C++ compiler\t\t: ${CMAKE_CXX_COMPILER}")
message(STATUS "Fortran compiler\t: ${CMAKE_Fortran_COMPILER}")
message(STATUS "Installation path\t: ${CMAKE_INSTALL_PREFIX}")
message(STATUS "Target architecture\t: ${ARCH}")

if(NOT ARCH STREQUAL "GENERIC")
  message(STATUS "")
  message(STATUS "==========================================")
  message(STATUS " Architecture-tuned build is ENABLED")
  message(STATUS "   ARCH = ${ARCH}")
  message(STATUS "   default MATRIXFORMAT = ${ARCH_DEFAULT_FORMAT}")
  if(ARCH_TUNED_ITEMS)
    message(STATUS " Compiled in for ${ARCH}:")
    foreach(item IN LISTS ARCH_TUNED_ITEMS)
      message(STATUS "   ${item}")
    endforeach()
  endif()
  if(ARCH STREQUAL "SXAT")
    message(STATUS " NEC libraries:")
    foreach(opt IN LISTS ARCH_SXAT_OPTIONS)
      if(${opt})
        message(STATUS "   ${opt} = ON")
      else()
        message(STATUS "   ${opt} = OFF")
      endif()
    endforeach()
  endif()
  message(STATUS " Implementations tuned for other")
  message(STATUS " architectures are not built in.")
  message(STATUS " !SOLVER, MATRIXFORMAT= picks among")
  message(STATUS " the formats this build carries.")
  message(STATUS "==========================================")
endif()

if(CMAKE_BUILD_TYPE MATCHES "DEBUG")
  message(STATUS "Defines\t\t: ${FrontISTR_DEFINITIONS}")
  message(STATUS "Include paths\t: ${FrontISTR_INCLUDE_DIRS}")
  message(STATUS "Library search path\t: ${CMAKE_PREFIX_PATH}")
  message(STATUS "Linking libraries\t: ${FrontISTR_LIBRARIES}")
endif()

###############################################################################
# Make configuration header
###############################################################################
configure_file(
  "${PROJECT_SOURCE_DIR}/FrontISTRConfig.h.in"
  "${PROJECT_BINARY_DIR}/FrontISTRConfig.h"
)

###############################################################################
# Build hecmw1, fistr1 and fistr
###############################################################################
# Build targets
# hecmw (libhecmw.a)
# fistr (libfistr.a)
# fistr1 (fistr1)
#
# Optional : rmerge, hecmw_part, hec2rcap, rconv, hecmw_vis1, neu2fstr
#
add_subdirectory(hecmw1)
add_subdirectory(fistr1)

###############################################################################
# Tests
###############################################################################
enable_testing()
add_subdirectory(tests)

find_package(Perl QUIET)
set(FRONTISTR_BENCHMARK_PERL_MODULES_FOUND 1)
if(PERL_FOUND)
  execute_process(
    COMMAND ${PERL_EXECUTABLE} -MJSON::PP -MDigest::SHA -MFile::Temp -MTime::HiRes -e 1
    RESULT_VARIABLE FRONTISTR_BENCHMARK_PERL_MODULES_FOUND
  )
endif()
include(ProcessorCount)
ProcessorCount(FRONTISTR_BENCHMARK_BUILD_JOBS)
if(NOT FRONTISTR_BENCHMARK_BUILD_JOBS)
  set(FRONTISTR_BENCHMARK_BUILD_JOBS 1)
endif()
if(PERL_FOUND AND FRONTISTR_BENCHMARK_PERL_MODULES_FOUND EQUAL 0)
  add_custom_target(benchmark
    COMMAND
      ${PERL_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/tests/performance/benchmark.pl
        --source-dir ${CMAKE_SOURCE_DIR}
        --build-dir ${CMAKE_BINARY_DIR}
        --cmake ${CMAKE_COMMAND}
        --build-jobs ${FRONTISTR_BENCHMARK_BUILD_JOBS}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    COMMENT "Benchmark configured tutorial cases against another revision"
    USES_TERMINAL
    VERBATIM
  )
else()
  message(STATUS "Perl or required Perl core modules not found: benchmark target is unavailable")
endif()

###############################################################################
# Package generator (deb, rpm, exe etc.)
###############################################################################
include(InstallRequiredSystemLibraries)
set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "Large-scale structural analysis program with FEM ")
set(CPACK_PACKAGE_DESCRIPTION_FILE "${CMAKE_CURRENT_SOURCE_DIR}/README.md")
set(CPACK_RESOURCE_FILE_LICENSE "${CMAKE_CURRENT_SOURCE_DIR}/License.txt")
set(CPACK_PACKAGE_VENDOR "FrontISTR Commons")
set(CPACK_PACKAGE_NAME "${PROJECT_NAME}")
set(CPACK_PACKAGE_VERSION_MAJOR "${VERSION_MAJOR}")
set(CPACK_PACKAGE_VERSION_MINOR "${VERSION_MINOR}")
set(CPACK_PACKAGE_VERSION_PATCH "${VERSION_PATCH}")
set(CPACK_PACKAGE_VERSION "${VERSION_MAJOR}.${VERSION_MINOR}.${VERSION_PATCH}")
set(CPACK_PACKAGE_CONTACT "${CPACK_PACKAGE_VENDOR}")
if(WIN32 AND NOT UNIX)
  # Windows
else()
  # Unix
  set(CPACK_BINARY_DEB ON)
  set(CPACK_BINARY_RPM ON)
  set(CPACK_GENERATOR "TBZ2;DEB;RPM")
  set(CPACK_STRIP_FILES ON)
endif()
include(CPack)
