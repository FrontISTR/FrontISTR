###############################################################################
# Copyright (c) 2026 FrontISTR Commons
# This software is released under the MIT License, see License.txt
###############################################################################

# Runs PROGRAM with INTEGPOINTS set to NTHICK in a copy of the J2 shell mesh.
# Checks that an out-of-range count produces the expected message and exit status 3.
file(MAKE_DIRECTORY "${WORK_DIR}")
file(READ "${MODEL}.msh" mesh)
set(section_points "(!SECTION[^\n]*TYPE[ \t]*=[ \t]*SHELL[^\n]*\n[^!,\n]+,[ \t]*)[0-9]+")
if(NOT mesh MATCHES "${section_points}")
  message(FATAL_ERROR "No thickness integration count found in the SHELL section of ${MODEL}.msh")
endif()
string(REGEX REPLACE "${section_points}" "\\1${NTHICK}" mesh "${mesh}")
file(WRITE "${WORK_DIR}/model.msh" "${mesh}")
configure_file("${MODEL}.cnt" "${WORK_DIR}/model.cnt" COPYONLY)
file(WRITE "${WORK_DIR}/hecmw_ctrl.dat"
  "!MESH, NAME=fstrMSH, TYPE=HECMW-ENTIRE\nmodel.msh\n!CONTROL, NAME=fstrCNT\nmodel.cnt\n"
  "!RESULT, NAME=fstrRES, IO=OUT\nmodel.res\n")
execute_process(COMMAND "${PROGRAM}" -t 1 WORKING_DIRECTORY "${WORK_DIR}"
  RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE errors)
if(NOT "${status}" STREQUAL "3" OR
    NOT "${output}${errors}" MATCHES "Elastoplastic MITC4 shells require 2 to 15 thickness integration points in !SECTION")
  message(FATAL_ERROR "INTEGPOINTS=${NTHICK}: expected a model error (3), got exit status ${status}\n${output}${errors}")
endif()
