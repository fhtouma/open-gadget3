#!/bin/bash

### tempstep_1a_bicg
make clean
make CONFIG=tests/TemperatureStep/conduction_1a_wendlandc6_bicg.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/TemperatureStep/conduction_1a_wendlandc6.par
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_tempstep_1a_bicg.info

# clean up
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete

### conduction_1a
make clean
make CONFIG=tests/TemperatureStep/conduction_1a_wendlandc6.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/TemperatureStep/conduction_1a_wendlandc6.par
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_conduction_1a.info

# clean up
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete

### conduction_1b_bicg
make clean
make CONFIG=tests/TemperatureStep/conduction_1b_wendlandc6_bicg.Config.sh -j
$OPENGADGET3_EXE_COMMAND tests/TemperatureStep/conduction_1b_wendlandc6.par
rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_conduction_1b_bicg.info

# clean up
make clean
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete
