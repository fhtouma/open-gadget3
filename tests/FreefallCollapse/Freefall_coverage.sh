#!/bin/bash

### SPH
make clean
make CONFIG=tests/FreefallCollapse/FREEFALL-SPH.Config.sh -j 4
$OPENGADGET3_EXE_COMMAND tests/FreefallCollapse/FREEFALL-SPH.parameters.tex
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_FreefallSPH.info

# clean up
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete

### MFM
make clean
make CONFIG=tests/FreefallCollapse/FREEFALL-MFM.Config.sh -j 4
$OPENGADGET3_EXE_COMMAND tests/FreefallCollapse/FREEFALL-MFM.parameters.tex
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_FreefallMFM.info

# clean up
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete

### PES
make clean
make CONFIG=tests/FreefallCollapse/FREEFALL-PES.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/FreefallCollapse/FREEFALL-PES.parameters.tex
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_FreefallPES.info

# clean up
make clean
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete
