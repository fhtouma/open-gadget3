#!/bin/bash            # this line only there to enable syntax highlighting in this file

##################################################
#  enable/Disable compile-time options as needed #
##################################################

ACC
ACC_OPENACC

ACC_PROTO
ACC_NGB
ACC_ASYNC
ACC_GRAVITY
ACC_HSML
ACC_GRADIENTS
ACC_HYDRA
ACC_CONDUCTION

WAKEUP=0
AR_XMAS_TREE=scaled    # should be set to 'scale' or 'fixed'

#-------------------------------------- Some General settings
VERBOSE_LEVEL=2
EXPERT_LEVEL=42

#-------------------------------------- Suggested settings for special behaviour
KD_LIMIT_DIVV=30
SUBFIND_DO_NOT_COUNT_IN_PARALLEL
KD_FAST_SINGLE_GUESS
KD_DEBUG_SMALL_TIMESTEPS=4
NOTEST_FOR_IDUNIQUENESS
KD_RESTRICT_NEIGHBOURS
KD_BUFFER_MANAGEMENT=0.9
KD_RESTRICT_MAXVEL=5000.0
WRITE_INFO_BLOCK               # Enables writing the INFO block
WRITE_KEY_FILES=1
SYNCRONIZ_OUTPUT

#--------------------------------------- Special settings for this setup
LONGIDS
PERIODIC
MULTIPLEDOMAINS=16
TOPNODEFACTOR=16
DOUBLEPRECISION=3

#--------------------------------------- Basic operation mode of code
COOLING
SFR

#--------------------------------------- SPH Settings
WENDLAND_C6_KERNEL        # Switch to Wendland C6 kernel
TIME_DEP_ART_VISC=2           # Enables time dependend viscosity
ARTIFICIAL_CONDUCTIVITY    # enables Price-Monaghan artificial conductivity
TIME_DEP_ART_COND=2

#--------------------------------------- TreePM Options
EVALPOTENTIAL           # computes gravitational potential            

#--------------------------------------- SFR/feedback model
STELLARAGE
WINDS

#------------------------------------ # [options from LT and DF]
LT_MAX_TEMP_FEEDBACK=5.0e8
LT_USE_TRUENGB
LT_METAL_COOLING_WAL
LT_STELLAREVOLUTION         # enable stellar evolution+
LT_NMet=16                  # number of species
LT_PM_LIFETIMES             # use Padovani&matteucci 1993 lifetimes
LT_STARS_GUESSHSML
LT_WIND_VELOCITY=350.0     # set the winds' velocity in km/s
ALL_EXCLUDE_WINDS_FROM_COOLING
ALL_EXCLUDE_WINDS_FROM_FEEDBACK

#-------------------------------------- AGN stuff
BLACK_HOLES             # enables Black-Holes (master switch)
LS_BLACK_HOLES_SPIN_EVOLUTION
AD_DYNFRIC

#--------------------------------------- Thermal conduction
CONDUCTION
CONDUCTION_SATURATION

#---------------------------------------- On the fly FOF groupfinder
FOF                                # enable FoF output
FOF_PRIMARY_LINK_TYPES=2           # 2^type for the primary dark matter type
FOF_SECONDARY_LINK_TYPES=1+16+32   # 2^type for the types linked to nearest primaries                                                             
SUBFIND                            # enables substructure finder
DENSITY_SPLIT_BY_TYPE=1+2+16+32    # 2^type for whch the densities should be calculated seperately
KD_ALTERNATIVE_GROUP_SORT
MAX_NGB_CHECK=3                    # Max numbers of neighbours for sattlepoint detection (default = 2)
KEEP_HSML_AS_GUESS                 # keep using hsml for gas particles in subfind_density
LINKLENGTH=0.16                    # Linkinglength for FoF (default=0.2)
NO_GAS_CLOUDS                      # Do not accept pure gaseous substructures
WRITE_SUB_IN_SNAP_FORMAT           # Save subfind results in snap format
WRITE_SUB_COLLECTIVELY             # Conmbines several subfind outputs from MPI tasts
LT_ADD_GAL_TO_SUB=12               # Adds optical luminosities in 6 bands to subhalos
INTERP_OBSERVER_FRAME=144
DUSTATT=11                         # Includes dust attenuation into the luminosity calculation (using 11 radial bins)
OBSERVER_FRAME                     # If defined, use CB07 Observer Frame Luminosities, otherwise CB07 Rest Frame Luminosities
SO_BAR_INFO                        # Adds temperature, Lx, bfrac, etc to Groups
SUBFIND_COUNT_BIG_HALOS=1e4        # Adds extra blocks for Halos with M_TopHat > SUBFIND_COUNT_BIG_HALOS
NO_SAVE_OF_HSML
NO_FOF_OUTPUT                      # Does not output the group tabs in separate files
NEW_FILTERS
KD_MAIN_HALO
KD_ID_LIST_OPTIMIZATION
SUBFIND_ID_OVERBOOK_FACTOR=30

OLD_KERNEL
AR_FIX_ASSIGN
AR_FIX_TIME_DEP_ART_COND
