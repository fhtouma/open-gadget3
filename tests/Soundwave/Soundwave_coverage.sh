#!/bin/bash

### SPH
make clean
make CONFIG=tests/Soundwave/SOUNDWAVE-SPH.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/Soundwave/SOUNDWAVE-SPH.parameters.tex
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_SoundwaveSPH.info

# clean up
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete

### MFM
make clean
make CONFIG=tests/Soundwave/SOUNDWAVE-MFM.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/Soundwave/SOUNDWAVE-MFM.parameters.tex
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_SoundwaveMFM.info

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
lcov --capture --directory . --output-file coverage_SoundwavePES.info

# clean up
make clean
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete
