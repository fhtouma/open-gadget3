#!/bin/bash            # this line only there to enable syntax highlighting in this file

##################################################
#  Enable/Disable compile-time options as needed #
##################################################


#--------------------------------------- Basic operation mode of code
PERIODIC
COOLING
SFR
PMGRID=2048
MULTIPLEDOMAINS=64
TOPNODEFACTOR=4.
WRITE_INFO_BLOCK               # Enables writing the INFO block
KD_PM_NOSENDPOS
KD_PM_FASTGREENS
DS_SHIFT_BOX
FOF                                # enable FoF output
FOF_PRIMARY_LINK_TYPES=2           # 2^type for the primary dark matter type
FOF_SECONDARY_LINK_TYPES=1+16+32	 # 2^type for the types linked to nearest primaries
SUBFIND                            # enables substructure finder
DENSITY_SPLIT_BY_TYPE=1+2+16+32    # 2^type for whch the densities should be calculated seperately
MAX_NGB_CHECK=3                    # Max numbers of neighbours for sattlepoint detection (default = 2)
SUBFIND_SAVE_PARTICLELISTS         # Saves also phase-space and type variables parallel to IDs
SO_VEL_DISPERSIONS                 # computes velocity dispersions for as part of FOF SO-properties
KEEP_HSML_AS_GUESS                 # keep using hsml for gas particles in subfind_density
LINKLENGTH=0.16                    # Linkinglength for FoF (default=0.2)
NO_GAS_CLOUDS                      # Do not accept pure gaseous substructures
WRITE_SUB_IN_SNAP_FORMAT           # Save subfind results in snap format
OBSERVER_FRAME                     # If defined, use CB07 Observer Frame Luminosities, otherwise CB07 Rest Frame Luminosities
SO_BAR_INFO                        # Adds temperature, Lx, bfrac, etc to Groups
SUBFIND_COUNT_BIG_HALOS=1e4        # Adds extra blocks for Halos with M_TopHat > SUBFIND_COUNT_BIG_HALOS
STELLARAGE
WINDS
KD_BUFFER_MANAGEMENT=1
POWERSPEC_ON_OUTPUT
FIX_PATHSCALE_MPI_STATUS_IGNORE_BUG
OUTPUTACCELERATION
TIME_DEP_ART_VISC=2          # Enables time dependend viscosity
WAKEUP=3.0 		#4.0           # allows 2 timestep bins within kernel
NGB_INTERPOLATOR=4

#--------------------------------------- Luca's model
LT_USE_TRUENGB
LT_METAL_COOLING_WAL
LT_STELLAREVOLUTION        # enable stellar evolution
LT_NMet=16	#9                  # number of species
LT_PM_LIFETIMES            # use Padovani&matteucci 1993 lifetimes
LT_STARS_GUESSHSML
LT_WIND_VELOCITY=350.	#500.0   # set the winds' velocity in km/s

GL_CR_DUST	#with GL_CR_DUST either GL_DWEK or (esclusive) GL_GIVENGRAIN should be defined
		# the first follow dewk formalism to produce silicate grains, the
		# second respects a defined chemical composition
GL_GIVENGRAIN
GL_GIVENACC 	# to respect the same proportion of elements as that of GL_GIVENGRAIN also when accreting
GL_DUST_COOLING # cooling of hot gas due to ins collisions on grains
AR_MAX_DELAYTIME_AFFECTS_SIGNALVEL=1e-4
AR_FIX_ASSIGN
AR_FIX_ASSIGN_VERBOSE
NONEQUILIBRIUM	
CMB
RADIATION

UM_CHEMISTRY        #<<<<<<< enable met/HD non-eq. chemistry
UM_NEW_RATES
UM_NEW_RATES_HG97
UM_CHEMISTRY_INISET
UM_HD_COOLING
UM_LJ_H2_SHIELD
UM_HI_SHIELD_MED        # z-median HI shielding (skip table)
ALL_EXCLUDE_WINDS_FROM_COOLING
UM_CUT_MOLECULES
UM_MET_NONEQ_CORRECTIONS
UM_MET_IN_NONEQ_COOLING
