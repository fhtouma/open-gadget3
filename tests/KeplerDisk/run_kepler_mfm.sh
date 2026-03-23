#!/bin/bash
${OPENGADGET3_TEST_PREAMBLE_COMMAND}
source tests/configure_systype.sh
rm -rf snap_???
make clean CONFIG=tests/KeplerDisk/KEPLER-MFM.Config.sh
make CONFIG=tests/KeplerDisk/KEPLER-MFM.Config.sh -j
wget http://www.tapir.caltech.edu/~phopkins/sims/keplerian_ics.hdf5 # get initial conditions
$OPENGADGET3_EXE_COMMAND tests/KeplerDisk/KEPLER-MFM.parameters.tex
rm keplerian_ics.hdf5 # remove initial conditions file after completion
python3 tests/KeplerDisk/verify_kepler.py MFM
