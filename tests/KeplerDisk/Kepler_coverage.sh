#!/bin/bash

wget http://www.tapir.caltech.edu/~phopkins/sims/keplerian_ics.hdf5 # get initial conditions

### MFM
make clean
make CONFIG=tests/KeplerDisk/KEPLER-MFM.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/KeplerDisk/KEPLER-MFM.parameters.tex
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_KeplerDiskMFM.info

# clean up
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete

### SPH
make clean
make CONFIG=tests/KeplerDisk/KEPLER-SPH.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/KeplerDisk/KEPLER-SPH.parameters.tex
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_KeplerDiskSPH.info

# clean up
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete

### PES
make clean
make CONFIG=tests/KeplerDisk/KEPLER-PES.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/KeplerDisk/KEPLER-PES.parameters.tex
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_KeplerDiskPES.info

# clean up
make clean
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete
rm keplerian_ics.hdf5 # remove initial conditions file after completion
