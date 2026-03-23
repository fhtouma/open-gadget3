#!/bin/bash
echo "Loading modules for the Physik clusters at LMU - CPU"

export SYSTYPE=LMUPhysik-CPU
export OMP_PROC_BIND=close

ml spack/2024.07
ml gcc/13.2.0
ml gsl/2.7.1-gcc-13.2.0
ml openmpi/5.0.0-gcc-13.2.0
ml hdf5/1.14.3-gcc-13.2.0-openmpi
ml fftw/3.3.10-gcc-13.2.0-openmpi
