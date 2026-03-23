#!/bin/bash
echo "Loading cast/dorc modules"

# check if user is providing an argument. e.g: "gcc" or "intel"
if [ -n "$1" ]; then
    Compiler="$1"
fi

# If Compiler is still not set, default to intel
if [ -z "$Compiler" ]; then
    echo "Compiler is not set. Using default."
    Compiler="intel"
fi

module purge || true
if [ "$Compiler" == "intel" ]; then
    echo "Loading Cast modules with intel compiler."
    export SYSTYPE=Cast
    ml intel/20.0
    ml openmpi/intel
    ml tbb
    ml compiler-rt
    ml umf
    ml compiler
elif [ "$Compiler" == "gcc" ]; then
    echo "Loading Cast modules with gcc compiler."
    export SYSTYPE=Cast_gcc
    module load gnu-mpich
    module load gnu-openmpi
else
    echo "Invalid Compiler option: $Compiler. Please set it to either 'gcc' or 'intel'."
fi

export OMP_PROC_BIND=close
