#!/bin/bash
# Runs all config tests scripts in test subdirectories to verify that the
# OpenGadget3 code compiles correctly with various Config options
${OPENGADGET3_TEST_PREAMBLE_COMMAND}

# terminate if command returns anything else than and exit code 0
set -e
# keep track of the last executed command
trap 'last_command=$current_command; current_command=$BASH_COMMAND' DEBUG
# echo an error message before exiting
trap 'echo "\"${last_command}\" command ended with exit code $?."' EXIT

./tests/ConfigTests/compile_config1.sh
./tests/ConfigTests/compile_config_sh.sh
./tests/ConfigTests/compile_config_csf.sh
./tests/ConfigTests/compile_config_magneticum.sh
./tests/ConfigTests/compile_config_muppi.sh
./tests/ConfigTests/compile_config_dianoga_250xCRs.sh
./tests/ConfigTests/compile_config_chemistry.sh
