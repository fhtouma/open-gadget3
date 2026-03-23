#!/bin/bash            # this line only there to enable syntax highlighting in this file

##################################################
#  enable/Disable compile-time options as needed #
##################################################

PATCH_IO

ACC
ACC_OPENMP
ACC_PROTO
ACC_ASYNC
ACC_GRAVITY
OLD_KERNEL
AR_FIX_ASSIGN
AR_FIX_TIME_DEP_ART_COND

#-------------------------------------- Some General settings
TIMER_LEVEL=2
VERBOSE_LEVEL=2
EXPERT_LEVEL=42

DISABLE_MEMORY_MANAGER=2

NOTEST_FOR_IDUNIQUENESS
KD_RESTRICT_NEIGHBOURS
KD_BUFFER_MANAGEMENT=0.9
KD_RESTRICT_MAXVEL=5000.0
WRITE_INFO_BLOCK               # Enables writing the INFO block
SYNCRONIZ_OUTPUT
NOSTOP_WHEN_BELOW_MINTIMESTEP

#--------------------------------------- Special settings for this setup
LONGIDS
PERIODIC
MULTIPLEDOMAINS=16
TOPNODEFACTOR=32
DOUBLEPRECISION=1

#--------------------------------------- SPH Settings
WENDLAND_C6_KERNEL        # Switch to Wendland C6 kernel

#--------------------------------------- TreePM Options
PMGRID=640
ASMTH=1.5
RCUT=6.0
EVALPOTENTIAL           # computes gravitational potential            
