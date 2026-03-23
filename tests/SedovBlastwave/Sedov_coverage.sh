#!/bin/bash

### MFM
make clean
make CONFIG=tests/SedovBlastwave/SEDOV-MFM.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/SedovBlastwave/SEDOV-MFM.parameters.tex
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_SedovBlastWaveMFM.info

# clean up
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete

### SPH
make clean
make CONFIG=tests/SedovBlastwave/SEDOV-SPH.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/SedovBlastwave/SEDOV-SPH.parameters.tex
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_SedovBlastWaveSPH.info

# clean up
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete

### PES
make clean
make CONFIG=tests/SedovBlastwave/SEDOV-PES.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/SedovBlastwave/SEDOV-PES.parameters.tex
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_SedovBlastWavePES.info

# clean up
make clean
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete
