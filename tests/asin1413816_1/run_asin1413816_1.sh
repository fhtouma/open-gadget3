#!/bin/bash 
set -e
${OPENGADGET3_TEST_PREAMBLE_COMMAND}
source tests/configure_systype.sh
rm -rf snap_???

# get ICs
wget -q https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/asin1413816_1x/d1413816_1d_6r_center_1920.ic_gas

# get Coolingtables
wget -q https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CoolingTablesWSS08.tar.gz
tar -xf CoolingTablesWSS08.tar.gz
rm CoolingTablesWSS08.tar.gz*

# The SED files for the galaxy properties computed by SubFind:
wget -q https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CB07_new.tar.gz
tar -xf CB07_new.tar.gz
rm CB07_new.tar.gz*

# The yield tables
wget -q https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/AGB_Karakas.yields
wget -q https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/Ia_thielemann.yields
wget -q https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/Massive_Kobayashi.yields

# The IMF, SFR, metals, filter files
wget -q https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/SFs
wget -q https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/Chabrier_pow_new.IMF
wget -q https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/metals.dat
wget -q https://wwwmpa.mpa-garching.mpg.de/HydroSims/Tests/CosmologicalPerformanceTests/filters.dat

# make code
make clean CONFIG=tests/asin1413816_1/asin1413816_1.Config.sh
make CONFIG=tests/asin1413816_1/asin1413816_1.Config.sh -j

# run code
$OPENGADGET3_LARGE_COMMAND tests/asin1413816_1/dianoga_gal_g1.par
# restart
$OPENGADGET3_LARGE_COMMAND tests/asin1413816_1/dianoga_gal_g1.par 1

# remove files
rm outputs filters.dat* metals.dat* Chabrier_pow_new.IMF* SFs* Massive_Kobayashi.yields* Ia_thielemann.yields* AGB_Karakas.yields* d1413816_1d_6r_center_1920.ic_gas*
rm -rf CB07_new CoolingTablesWSS08

# make clean
make clean CONFIG=tests/asin1413816_1/asin1413816_1.Config.sh
