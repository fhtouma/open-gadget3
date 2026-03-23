#!/bin/bash
# terminate if command returns anything else than and exit code 0
set -e

${OPENGADGET3_TEST_PREAMBLE_COMMAND}
source tests/configure_systype.sh

source Build/LMUPhysik-GPU_build.sh
make clean CONFIG=tests/ConfigTests/OpenACC_Box4_Config.sh
make CONFIG=tests/ConfigTests/OpenACC_Box4_Config.sh -j || true
make CONFIG=tests/ConfigTests/OpenACC_Box4_Config.sh -j
