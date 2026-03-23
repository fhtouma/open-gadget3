#!/bin/bash
${OPENGADGET3_TEST_PREAMBLE_COMMAND}
source tests/configure_systype.sh
rm -rf snap_???
make clean CONFIG=tests/Soundwave/SOUNDWAVE-MFM.Config.sh
make CONFIG=tests/Soundwave/SOUNDWAVE-MFM.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/Soundwave/SOUNDWAVE-MFM.parameters.tex
python3 tests/Soundwave/verify_soundwave.py MFM
