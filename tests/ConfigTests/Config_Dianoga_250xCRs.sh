#!/bin/bash            # this line only there to enable syntax highlighting in this file

CONDUCTION                  # Thermal Conduction
MAGNETIC                    # Turns on B Field (including induction eqn)
LMB_SPECTRAL_CRs            # Turns on CRs

#--------------------------------------- Special run descriptions
PERIODIC                    # Enable Periodic
DS_SHIFT_BOX                # Shift box from origin (needed for Dianoga setup)
DOUBLEPRECISION=1           # Select the precission setting

#--------------------------------------- TreePM Options
PMGRID=1576
PLACEHIGHRESREGION=55
ENLARGEREGION=1.1
#SINGLEPRECISION_FFTW
EVALPOTENTIAL           # computes gravitational potential


#------------------------------------- SPH setup
WENDLAND_C4_KERNEL          # Switch to Wendland C4 kernel
TIME_DEP_ART_VISC=2           # Enables time dependend viscosity
JD_VTURB		    # Compute vturb,vrms,vblk

#------------------------------------- Shockfinder options
SHOCKFINDER


#------------------------------------- Thermal conduction
CONDUCTION_SATURATION
CONDUCTION_INCLUDEMAGNETIC   # Switch on anisotropic conduction    
CONDUCTION_BICGSTAB          # Use Bi-Conjugant Gradient Solver (needed for MHD)
CONDUCTION_INCLUDEMAGNETIC_ISOTROPISED
CONDUCTION_INCLUDEMAGNETIC_PERPENDICULAR

#------------------------------------- MHD settings (induction equation)
MAGNETIC_DIFFUSION          # Turns on physical dissipation
MAGNETIC_DIFFUSION_LIMIT
BINISET

# ----------------------------------- CR options
LMB_CR_PROTONS=12                # number of proton bins
LMB_CR_ELECTRONS=48              # number of electron bins
LMB_DPP                          # turbulent re-acceleration switch -> expensive and value is slightly too low
LMB_CR_B_ANGLE                   # magnetic field angle dependent acceleration efficiency (recommended)
LMB_CR_INF_FAIL_SWITCH           # sets CR properties to 0 if NaN or Inf is found
LMB_CRs_NO_ADIABATIC_INFLUX      # closed lower boundaries for adiabatic compression (recommended for cosmo sims)
LMB_CR_OUTPUT_SYNCHROTRON        # compute the synchrotron emissivity at every snapshot (expensive!)


#--------------------------------------- Additional output
WRITE_INFO_BLOCK               # Enables writing the INFO block
OUTPUTPOTENTIAL
KD_OUTPUT_NGBS
PHIDOT
DEBUG                     # enables core-dumps and FPU exceptions
VERBOSE_LEVEL=2

#--------------------------------------- Optimizations
MULTIPLEDOMAINS=16
TOPNODEFACTOR=16

#--------------------------------------- Internal settings
KD_BUFFER_MANAGEMENT=0.3
KD_RESTRICT_MAXVEL=5000.0
KD_RESTRICT_NEIGHBOURS
SYNCRONIZ_OUTPUT               # Writes output only at global time steps
NOTEST_FOR_IDUNIQUENESS
