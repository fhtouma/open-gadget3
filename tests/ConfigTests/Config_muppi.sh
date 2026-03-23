#!/bin/bash            # this line only there to enable syntax highlighting in this file

##################################################
#  Enable/Disable compile-time options as needed #
##################################################

#--------------------- Setting Level of expertise
EXPERT_LEVEL=42

#--------------------------------------- Basic operation mode of code
WENDLAND_C6_KERNEL        		# Switch to Wendland C6 kernel
PERIODIC
COOLING
SFR                       		# For the effective model to be on (i.e. SH03 + LT_stuff) you need: SFR, LT_STELLAREVOLUTION and LT_WIND_VELOCITY=a_given_value ON (all the flags within the section ---- MUPPI model have to be OFF)  -- Please, always check the SFs file, especially the value: SFTh
KD_RESTRICT_MAXVEL=5000.0
KD_RESTRICT_NEIGHBOURS

#--------------------------------------- TreePM Options
PMGRID=256                		# Recommended value for Dianoga; always keep this value, independent of resolution and object (e.g. dfrogin/asin)
KD_PM_NOSENDPOS
KD_PM_FASTGREENS
ASMTH=1.25                 		# For zoomed-in sims; use instead 1.5 for cosmological boxes; ASMTH increases the size of the transition region once the Tree is blended into the PM computation
RCUT=4.                 		# For zoomed-in sims; use instead 6. for cosmological boxes; RCUT increases the radius for the force computation once the Tree is blended into the PM calculation

#-------------------------------------- This is only for the PM part in zoom-in simulations
PLACEHIGHRESREGION=55
ENLARGEREGION=1.1
HIGHRES_PMGRID=256        		# For dfrogin 25x; 512 dfrogin 250x; 128 asin 25

#--------------------------------------- Multi-Domain and Top-Level Tree options
MULTIPLEDOMAINS=16
TOPNODEFACTOR=3

#---------------------------------------- Single/Double Precision
DOUBLEPRECISION=1                    	# Set to 1 for zoom / Muppi, can be set to 3 for large cosmological volumes
INPUT_IN_DOUBLEPRECISION		# For ICs in double precision (e.g. Aq-C)

#--------------------------------------- SFR/feedback model
STELLARAGE
WINDS
ALL_EXCLUDE_WINDS_FROM_FEEDBACK         # Wind particles are excluded from receiving thermal (stellar feedback) energy and metals from star particles

#--------------------------------------  MUPPI
#-------- if you switch any of the following options ON, please switch LT_WIND_VELOCITY OFF
GM_MUPPI                                                        # MUPPI master switch; if you use it, switch LT_WIND_VELOCITY off
GM_MV_MUPPI_NOWU                                                # No wake up for and from MP particles
MV_GM_STELLAR_KIN_FB2                                           # Valentini+2017 FB2 kinetic stellar feedback model
MV_GM_STELLAR_KIN_FB2_OUTPUT                                    # Additional output for galactic outflows
GM_MUPPI_WARNINGS                                               # Turns on warning messages in MUPPI
MV_UPDATE_TDYN_FOR_STARFORMATION                                # Dynamical time of cold gas updated during MP stage to compute the SFR
MV_KRUMHOLZ_MOLECULAR_FRACTION                                  # Krumholz law to estimate the molecular gas fraction; if off, Blitz and Rosolowski
MV_KRUMHOLZ_MOLECULAR_FRACTION_CLUMPINESS=0.1                   # Krumholz clumping factor to reach high density for the model to be valid (see Valentini+ 23 for details)
MV_KRUMHOLZ_MOLECULAR_FRACTION_OUTPUT                           # Output for star-forming particles when Krumholz law is on
MV_OUTPUT_MMOL                                                  # Molecular gas mass written in snapshot

MV_EARLY_FB_HIGH_SN_ENERGY_FOR_LOW_Z=10.                        # Switches stellar feedback from low-metallicity (Z<MIN_METALLICITY) environments on
MV_EARLY_FB_HIGH_SN_ENERGY_FOR_LOW_Z_OUTPUT                     # Additional output for stellar feedback from low-metallicity environments

MV_GM_AGNMUPPI                                                  # Master switch for AGN_MUPPI (see Valentini+ 2020)
#MV_GM_AGNMUPPI_OUTPUT                                           # Additional output for AGN_MUPPI
MV_GM_COVER_FACT_MCLS=1                                         # Coupling factors for AGN feedback energy computed according to the covering factor of the cold and hot phases, molecular cloud linear size=1 pc

#-------------------------------------- AGN stuff
BLACK_HOLES             					# Master switch for Black-Holes 
EVALPOTENTIAL           					# Computes the gravitational potential
AD_DYNFRIC              					# Dynamical friction by Alice Damiano, needs BlackHoleFrictionForceOn to be activated in the param. file

#---------------------------------------- On the fly FOF groupfinder
FOF                                  		# enables FoF output
FOF_PRIMARY_LINK_TYPES=2             		# 2^type for the primary dark matter type
FOF_SECONDARY_LINK_TYPES=1+16+32	 	# 2^type for the types linked to nearest primaries
DENSITY_SPLIT_BY_TYPE=1+2+16+32      		# 2^type for which the densities should be calculated seperately
LINKLENGTH=0.16                      		# Linkinglength for FoF (default=0.2)

#-------------------------------------------- Things for special behaviour
NOTEST_FOR_IDUNIQUENESS

#-------------------------------------------- Output/Input options
SYNCRONIZ_OUTPUT
OUTPUTPOTENTIAL				        # outputs gravitational potential
OUTPUTTIMESTEP				        # outputs timesteps
GM_GRADRHO_OUT				        # outputs density gradient
WRITE_INFO_BLOCK           	    		# enables writing the INFO block

ARTIFICIAL_CONDUCTIVITY    		     	# enables Price-Monaghan artificial conductivity; if ON, switch CONDUCTION and CONDUCTION_SATURATION OFF

#--------------------------------------- LT model
LT_METAL_COOLING_WAL

#--------------------------------------- STELLAR EVOLUTION options
LT_STELLAREVOLUTION        			# enables stellar evolution
LT_NMet=16                  			# number of metal species
LT_PM_LIFETIMES            			# uses Padovani & Matteucci 1993 lifetimes
LT_MAX_TEMP_FEEDBACK=5.0e8
LT_USE_TRUENGB
