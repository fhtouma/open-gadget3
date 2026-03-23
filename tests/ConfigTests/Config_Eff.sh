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

#--------------------------------------- SFR/feedback model
STELLARAGE
WINDS
LT_WIND_VELOCITY=350.0			# Wind velocity in the effective model Springel & Hernquist 2003
ALL_EXCLUDE_WINDS_FROM_FEEDBACK         # Wind particles are excluded from receiving thermal (stellar feedback) energy and metals from star particles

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
