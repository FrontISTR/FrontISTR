###############################################################################
# Copyright (c) 2027 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

# Environment of all the tests of a build with Open MPI. ctest reads this file before it runs them.
# The libraries for network hardware wait at every start of a program, also without the hardware,
# and the tests start thousands of short programs.
# A variable that is already set is kept. FRONTISTR_TEST_OPENMPI_ENV=OFF sets none of them.

if(NOT "$ENV{FRONTISTR_TEST_OPENMPI_ENV}" STREQUAL "OFF")
  # Open MPI 4: do not load the PSM libraries, which wait 0.1 s each. ofi is also off by default on Ubuntu.
  if(NOT DEFINED ENV{OMPI_MCA_mtl})
    set(ENV{OMPI_MCA_mtl} "^ofi,psm,psm2")
  endif()
  # Do not set OMPI_MCA_ess_singleton_isolated here: with ctest -j, the programs run without mpirun
  # would remove the temporary directory of each other. test.sh sets it with a directory of its own.
  # Open MPI 5 of Ubuntu links UCX, which takes 0.04 s to hook the memory functions. Without the hooks,
  # only the communication through UCX can become slower.
  if(NOT DEFINED ENV{UCX_MEM_EVENTS})
    set(ENV{UCX_MEM_EVENTS} n)
  endif()
  # libgomp, not Open MPI: some tests run more threads (processes x threads) than the CPUs, and the
  # waiting threads then keep the CPUs from the others. Let them sleep earlier.
  # GOMP_SPINCOUNT overrides OMP_WAIT_POLICY, so it is not set when the user has chosen the policy.
  if(NOT DEFINED ENV{GOMP_SPINCOUNT} AND NOT DEFINED ENV{OMP_WAIT_POLICY})
    set(ENV{GOMP_SPINCOUNT} 1000)
  endif()
endif()
