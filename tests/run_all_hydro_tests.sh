#!/bin/bash

${OPENGADGET3_TEST_PREAMBLE_COMMAND}
# Runs all scripts containing hydro tests in test subdirectories to verify the OpenGadget3 code

# terminate if command returns anything else than and exit code 0
set -e
# keep track of the last executed command
trap 'last_command=$current_command; current_command=$BASH_COMMAND' DEBUG
# echo an error message before exiting
trap 'echo "\"${last_command}\" command ended with exit code $?."' EXIT

# Standard (i.e. Density-Entropy) SPH tests
./tests/Soundwave/run_soundwave_sph.sh
./tests/SodShock/run_sodshock_sph.sh
./tests/SedovBlastwave/run_sedov_sph.sh

# Pressure-Entropy SPH tests
./tests/Soundwave/run_soundwave_pes.sh
./tests/SodShock/run_sodshock_pes.sh
./tests/SedovBlastwave/run_sedov_pes.sh

# MFM tests
./tests/Soundwave/run_soundwave_mfm.sh
./tests/SodShock/run_sodshock_mfm.sh # ???
./tests/SedovBlastwave/run_sedov_mfm.sh

# Conduction tests
./tests/TemperatureStep/run_tempstep_1a.sh
./tests/TemperatureStep/run_tempstep_1a_bicg.sh
./tests/TemperatureStep/run_tempstep_1b_bicg.sh

# Gravity tests
./tests/FreefallCollapse/run_freefall_sph.sh
./tests/FreefallCollapse/run_freefall_pes.sh
./tests/FreefallCollapse/run_freefall_mfm.sh
