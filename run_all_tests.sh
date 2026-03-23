#!/bin/bash
# Runs all scripts in test subdirectories to verify the OpenGadget3 code

${OPENGADGET3_TEST_PREAMBLE_COMMAND:=set -e}
export OPENGADGET3_TEST_PREAMBLE_COMMAND

# terminate if command returns anything else than and exit code 0
set -e
# keep track of the last executed command
trap 'last_command=$current_command; current_command=$BASH_COMMAND' DEBUG
# echo an error message before exiting
trap 'echo "\"${last_command}\" command ended with exit code $?."' EXIT

# Compile code with various common Config files
./tests/run_all_config_tests.sh

# Standard (i.e. Density-Entropy) SPH tests
./tests/run_all_hydro_tests.sh
