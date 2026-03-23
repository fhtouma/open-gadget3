#!/bin/bash            # this line only there to enable syntax highlighting in this file

##################################################
#  Enable/Disable compile-time options as needed #
##################################################

USE_MESHLESS_FINITE_MASS
STANDARD_KERNEL

#--------------------------------------- Basic operation mode of code
PERIODIC
COOLING
SFR
KD_BUFFER_MANAGEMENT=0.3

DENSITY_LESS_NGB_FACTOR=2
DENSITY_LESS_NGB_FACTOR_SUB=2

KD_RESTRICT_MAXVEL=5000.0
KD_MONITOR_PERFORMANCE=1.0

IMPORT_ALLtoALLv_FROM_G4
IMPORT_ALLtoALLv_FROM_G4_WHEN_TIMEBIN_ACTIVE_AFTER=14
AR_GREEN_TREE_HSML_FRACTION=0.5

KD_EXTRA_TREEALLOC_FACTOR_SUBFIND=1.5
LB_PRESSURE_DEPENDENT_ACCRETION

DS_SHIFT_BOX 

#--------------------------------------- TreePM Options
PMGRID=128
PLACEHIGHRESREGION=55
ENLARGEREGION=1.1

#--------------------------------------- PM Options

#--------------------------------------- Multi-Domain and Top-Level Tree options
MULTIPLEDOMAINS=16
TOPNODEFACTOR=16

#--------------------------------------- Things that are always recommended
WRITE_KEY_FILES=1               # Enables writing key index files
WRITE_INFO_BLOCK               # Enables writing the INFO block
SYNCRONIZ_OUTPUT               # Writes output only at global time steps

#---------------------------------------- Single/Double Precision
DOUBLEPRECISION=1

#---------------------------------------- On the fly FOF groupfinder 
FOF                                # enable FoF output
FOF_PRIMARY_LINK_TYPES=2           # 2^type for the primary dark matter type
FOF_SECONDARY_LINK_TYPES=1+16+32	 # 2^type for the types linked to nearest primaries
SUBFIND                            # enables substructure finder
DENSITY_SPLIT_BY_TYPE=1+2+16+32    # 2^type for whch the densities should be calculated seperately  
KD_ALTERNATIVE_GROUP_SORT
MAX_NGB_CHECK=3                    # Max numbers of neighbours for sattlepoint detection (default = 2)
KEEP_HSML_AS_GUESS                 # keep using hsml for gas particles in subfind_density
LINKLENGTH=0.16                    # Linkinglength for FoF (default=0.2)
NO_GAS_CLOUDS                      # Do not accept pure gaseous substructures
WRITE_SUB_IN_SNAP_FORMAT           # Save subfind results in snap format
WRITE_SUB_COLLECTIVELY             # Conmbines several subfind outputs from MPI tasts
LT_ADD_GAL_TO_SUB=12                # Adds optical luminosities in 6 bands to subhalos
INTERP_OBSERVER_FRAME=144
DUSTATT=11                         # Includes dust attenuation into the luminosity calculation (using 11 radial bins)
OBSERVER_FRAME                     # If defined, use CB07 Observer Frame Luminosities, otherwise CB07 Rest Frame Luminosities
SO_BAR_INFO                        # Adds temperature, Lx, bfrac, etc to Groups
SUBFIND_COUNT_BIG_HALOS=1e4        # Adds extra blocks for Halos with M_TopHat > SUBFIND_COUNT_BIG_HALOS
NO_SAVE_OF_HSML
NO_FOF_OUTPUT                    # Does not output the group tabs in separate files

#--------------------------------------- SFR/feedback model
STELLARAGE
WINDS

#-------------------------------------- AGN stuff
EVALPOTENTIAL           # computes gravitational potential

#-------------------------------------------- Things for special behaviour
NOTEST_FOR_IDUNIQUENESS

#--------------------------------------- Output/Input options
OUTPUTPOTENTIAL
PHIDOT

#--------------------------------------- Thermal conduction
CONDUCTION
CONDUCTION_SATURATION

#--------------------------------------- Real Cosmic Rays
JD_VTURB				 # Compute vturb,vrms,vblk
KD_RESTRICT_NEIGHBOURS

#--------------------------------------- SPH viscosity options
TIME_DEP_ART_VISC=2          # Enables time dependend viscosity

#--------------------------------------- degenerate equation of state
WAKEUP=3.0           /* allows 2 timestep bins within kernel */

#--------------------------------------- Luca's model
LT_METAL_COOLING_WAL

#....................................# STELLAR EVOLUTION options
LT_STELLAREVOLUTION        # enable stellar evolution
LT_NMet=16                  # number of species
LT_PM_LIFETIMES            # use Padovani&matteucci 1993 lifetimes
LT_STARS_GUESSHSML
