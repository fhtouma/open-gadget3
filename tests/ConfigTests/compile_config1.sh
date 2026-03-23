#!/bin/bash
# terminate if command returns anything else than and exit code 0
set -e

${OPENGADGET3_TEST_PREAMBLE_COMMAND}
source tests/configure_systype.sh

make clean CONFIG=tests/ConfigTests/Config1.sh
make CONFIG=tests/ConfigTests/Config1.sh -j

make clean CONFIG=tests/ConfigTests/Config1-MFM.sh
make CONFIG=tests/ConfigTests/Config1-MFM.sh -j
