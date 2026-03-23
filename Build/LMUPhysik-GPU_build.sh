#!/bin/bash
export SYSTYPE=LMUPhysik-GPU

ml purge || true
ml spack/2024.07
ml nvhpc/24.3
ml openmpi/5.0.0-nvhpc-cuda12.4
ml fftw/3.3.10-nvhpc-cuda12.4-openmpi
ml gsl/2.7.1-nvhpc
ml hdf5/1.14.3-nvhpc-cuda12.4-openmpi

export HDF5_DISABLE_VERSION_CHECK=1
