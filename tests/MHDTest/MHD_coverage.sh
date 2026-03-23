#!/bin/bash

### Seeding 
make clean
make CONFIG=tests/MHDTest/Config.sh -j 16
# run code
mpiexec -np 8 OpenGadget3 tests/MHDTest/paramfile_wc6.par

rm snap*

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_MHD.info

# clean up
make clean
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete
