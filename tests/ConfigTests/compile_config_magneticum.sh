#!/bin/bash
# terminate if command returns anything else than and exit code 0
set -e

${OPENGADGET3_TEST_PREAMBLE_COMMAND}
source tests/configure_systype.sh
make clean CONFIG=tests/ConfigTests/Config_Magneticum.sh
make CONFIG=tests/ConfigTests/Config_Magneticum.sh -j

make clean CONFIG=tests/ConfigTests/Config_Magneticum-MFM.sh
make CONFIG=tests/ConfigTests/Config_Magneticum-MFM.sh -j
