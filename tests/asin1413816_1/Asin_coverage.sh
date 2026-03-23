#!/bin/bash

### Asin 
# get ICs
wget https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/asin1413816_1x/d1413816_1d_6r_center_1920.ic_gas

# get Coolingtables
wget https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CoolingTablesWSS08.tar.gz
tar -xf CoolingTablesWSS08.tar.gz
rm CoolingTablesWSS08.tar.gz*

# The SED files for the galaxy properties computed by SubFind:
wget https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CB07_new.tar.gz
tar -xf CB07_new.tar.gz
rm CB07_new.tar.gz*

# The yield tables
wget https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/AGB_Karakas.yields
wget https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/Ia_thielemann.yields
wget https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/Massive_Kobayashi.yields

# The IMF, SFR, metals, filter files
wget https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/SFs
wget https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/Chabrier_pow_new.IMF
wget https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/metals.dat
wget https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/filters.dat

# get output file from diaonage simualtion - only 10 outputs
wget https://wwwmpa.mpa-garching.mpg.de/~kdolag/GadgetHowTo/Dianoga/outputs --http-user=HowTo --http-password=GadgetXXL

# make code
make clean
make CONFIG=tests/asin1413816_1/asin1413816_1.Config.sh -j 16

# run code
mpiexec -np 8 OpenGadget3 tests/asin1413816_1/dianoga_gal_g1.par

# create gcov files
echo "Creating coverage files for run"
find . -name "*.cpp" -exec gcov {} \;
lcov --capture --directory . --output-file coverage_Asin.info

# clean up
rm outputs filters.dat* metals.dat* Chabrier_pow_new.IMF* SFs* Massive_Kobayashi.yields* Ia_thielemann.yields* AGB_Karakas.yields* d1413816_1d_6r_center_1920.ic_gas*
rm -rf CB07_new CoolingTablesWSS08 restartfiles groups_*
make clean
find . -name "*.gcov" -type f -delete
find . -name "*.gcda" -type f -delete
find . -name "*.gcno" -type f -delete
