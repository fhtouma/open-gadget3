#!/bin/bash            # this line only there to enable syntax highlighting in this file

##################################################
#  Enable/Disable compile-time options as needed #
##################################################

#--------------------------------------- Basic operation mode of code
#PERIODIC
#COOLING
#SFR
#NUM_THREADS=4              # Now OpenMP works the same, so don't compile with OpenMP *and* PTHREADS !
#EXPERT_LEVEL=1             # Switch to define strickness of code and allow to use non-default parameters

#--------------------------------------- Kernel Options
#TWODIMS                    # Switch for 2D test problems
#ONEDIM                     # Switch for 1D test problems

#STANDARD_KERNEL            # Cubic Spline Kernel (Monaghan & Lattanzio 1985)
#QUINTIC_KERNEL             # Implementation of the Morris 1996 quintic spline kernel

#WENDLAND_C4_KERNEL         # Dehnen & Aly 2012, DesNumNgb=200

#--------------------------------------- Mshless Finite Mass (MFM)
# This implementation was originally based on the one in Gandalf, but with several modifications to allow its use in cosmological contexts.
# Not all physics is fully coupled to MFM yet. Especially, magnetic fields are not implemented yet.
# Also, not all star formation models are fully tested yet.
# More information can be found in:
# - Groth et al. 2023 (https://doi.org/10.1093/mnras/stad2717)
#USE_MESHLESS_FINITE_MASS   # use MFM instead of SPH
#SLOPE_LIMITER_NULL                # choice of slope limiter. Default (recommended): GIZMO
#SLOPE_LIMITER_ZERO_SLOPES
#SLOPE_LIMITER_AREPO
#SLOPE_LIMITER_SCALAR
#SLOPE_LIMITER_TVD_SCALAR
#SLOPE_LIMITER_TOLERANCE=0/1/2     # additional switch for SLOPE_LIMITER_GIZMO, default value: 1
#ROE_AVERAGE                       # more detailed setting of Riemann solver properties. (defualt)
#PVRS_APPROXIMATION
#TRRS_APPROXIMATION
#PAIRWISE_SLOPE_LIMITER_GIZMO_CODE # choice of additional pairwise limiters. default: GIZMO_PAPER
#MUSCL                             # Do do the half-step in face interpolation. Not recommended yet, as this scheme is not fully tested!
#RIEMANN_SOLVER_HLL                # Only use if you know what you are doing! Default RS is an exact one.
#HLLC_RIEMANN_VERSION=1/2/3        # default: 3. Decide, which implementation of this Riemann solver described by Toro (1, 2 or 3) to use.
#RIEMANN_SOLVER_ROE
#DONT_BIN_MFM_FLUXES               # do not add fluxes pairwise to both interacting particles, but process them individually. pairwise fluxes lead to some speedup of mfm flux calculation.
#MFM_OUTPUT_GRADIENTS              # Write the mfm gradients into snapshots.

#--------------------------------------- TreePM Options
#PMGRID=256
#GRIDBOOST=2
#ASMTH=1.25
#RCUT=4.5
#PLACEHIGHRESREGION=55
#ENLARGEREGION=1.1

#--------------------------------------- Multi-Domain and Top-Level Tree options
#MULTIPLEDOMAINS=4
#TOPNODEFACTOR=3.0

#--------------------------------------- Things that are always recommended
#WRITE_KEY_FILES                # Enables writing key index files
#WRITE_INFO_BLOCK               # Enables writing the INFO block
#PROCESS_TIMES_OF_OUTPUTLIST    # Chooses the outputtime closest to any global step
#SYNCRONIZ_OUTPUT               # Writes output only at global time steps

#---------------------------------------- Single/Double Precision
#DOUBLEPRECISION
#SINGLEPRECISION_FFTW
#OUTPUT_IN_DOUBLEPRECISION # snapshot files will be written in double precision
#INPUT_IN_DOUBLEPRECISION


#----------------------------------------
#SOFTDOUBLEDOUBLE          # needs to be set if a C++ software implementation of 128bit double-double precision should be used


#---------------------------------------- On the fly FOF groupfinder
#FOF                                # enable FoF output
#FOF_PRIMARY_LINK_TYPES=2           # 2^type for the primary dark matter type
#FOF_SECONDARY_LINK_TYPES=1+16+32	 # 2^type for the types linked to nearest primaries
#FOF_GROUP_MIN_LEN=32               # default is 32
#SUBFIND                            # enables substructure finder
#DENSITY_SPLIT_BY_TYPE=1+2+16+32    # 2^type for whch the densities should be calculated seperately
#MAX_NGB_CHECK=3                    # Max numbers of neighbours for sattlepoint detection (default = 2)
#SUBFIND_SAVE_PARTICLELISTS         # Saves also phase-space and type variables parallel to IDs
#SO_VEL_DISPERSIONS                 # computes velocity dispersions for as part of FOF SO-properties
#ORDER_SNAPSHOTS_BY_ID
#SAVE_HSML_IN_IC_ORDER              # will store the hsml-values in the order of the particles in the IC file
#ONLY_PRODUCE_HSML_FILES            # only carries out density estimate
#KEEP_HSML_AS_GUESS                 # keep using hsml for gas particles in subfind_density
#LINKLENGTH=0.16                    # Linkinglength for FoF (default=0.2)
#NO_GAS_CLOUDS                      # Do not accept pure gaseous substructures
#WRITE_SUB_IN_SNAP_FORMAT           # Save subfind results in snap format
#WRITE_SUB_COLLECTIVELY             # Save subfind results collectively in as many files as per snapshot
#LT_ADD_GAL_TO_SUB=12                # Adds optical luminosities in 6 bands to subhalos
#DUSTATT=11                         # Includes dust attenuation into the luminosity calculation (using 11 radial bins)
#OBSERVER_FRAME                     # If defined, use CB07 Observer Frame Luminosities, otherwise CB07 Rest Frame Luminosities
#INTERP_OBSERVER_FRAME=144          # Interolates between the original tables to allow to produce outputs at any time
#SO_BAR_INFO                        # Adds temperature, Lx, bfrac, etc to Groups
#SUBFIND_COUNT_BIG_HALOS=1e4        # Adds extra blocks for Halos with M_TopHat > SUBFIND_COUNT_BIG_HALOS
#KD_ALTERNATIVE_GROUP_SORT          # Alternative way to sort the Groups/SubGroupe before writing
#SUBFIND_READ_FOF
#SUBFIND_ALTERNATIVE_COLLECTIVE
#SUBFIND_RESHUFFLE_CATALOGUE
#SUBFIND_RESHUFFLE_AND_POTENTIAL    #needs -DSUBFIND_RESHUFFLE_CATALOGUE and COMPUTE_POTENTIAL_ENERGY
#SUBFIND_DENSITY_AND_POTENTIAL       #only calculated density and potential and write them into snapshot

#--------------------------------------- Adaptive Gravitational Softening (F. Iannuzzi)
#ADAPTGRAVSOFT
#AGS_UPDATEALLPARTICLES
#AGS_NOCORRECTION
#AGS_OUTPUTGRAVSOFT
#AGS_OUTPUTGRAVNUMDENS
#AGS_OUTPUTZETA
#AGS_OUTPUTOMEGA
#AGS_OUTPUTCORR
#AGS_OUTPUTNGBS
#AGS_MAXSOFT=1000
#AGS_MINSOFT=0.001

#--------------------------------------- SFR/feedback model
#GENERATIONS=1           # the number of stars a gas particle may spawn
#METALS
#STELLARAGE
#WINDS
#QUICK_LYALPHA
#ISOTROPICWINDS
#MODIFIED_SFR
#ALTERNATIVE_SFR

#-------------------------------------- AGN stuff
#BLACK_HOLES             # enables Black-Holes (master switch)
#BH_THERMALFEEDBACK      # couple a fraction of the BH luminosity into surrounding gas
#EVALPOTENTIAL           # computes gravitational potential

#KD_BUFFER_MANAGEMENT=1
#-------------------------------------- Some use-full adds
#KD_FRICTION_DYNAMIC             # Calculates environment dependent terms dynamically


#-------------------------------------- GM BH repositioning and energy deposition scheme
#GM_BH_EVAPORATE_COLD_CLOUDS     # Put a gas particle out of star formation if BH energy is enough to destroy the cold phase

#--------------------------------------- PB Options for BH Kinetic Feedback (Barai et al. 2016)
#
#PB_BH_KIN_EJECT_PART_INSIDE_CONE       # Consider to Kick only particles inside a Bi-Conical volume around BH.
#PB_BH_KIN_CONE_ANGLE_DEG=45.0          # Angle of conical surface from cone axis.
#
##PB_BH_KIN_SET_MIN_BH_SMOOTHING         # Minimum distance for BH neighbor search --- following must be on.
##PB_MIN_BH_SMOOTHING_FACTOR=5.0         # Min BH Smoothing = PB_MIN_BH_SMOOTHING_FACTOR * BH Softening.
#
##PB_BH_KIN_FEED_DECOUPLE_WIND           # Decouple kicked wind particles from hydrodynamic interactions of remaining gas.
##PB_BH_WIND_FREE_TRAVEL_LENGTH=50.0     # Distance (kpc/h) the kicked particles travel freely when decoupled.
##PB_BH_WIND_FREE_TRAVEL_DENSFAC=0.2     # Density factor upto which kicked particles travel when decoupled.
#
#PB_BH_KINETIC_FEEDBACK                   # Kinetic Feedback from AGN (equations from Barai et al. (2014)).
#PB_BH_KIN_ENERGY_DRIVEN                  # Energy-driven AGN wind prescription.
#PB_BH_WIND_VELOCITY=2.0e+3               # Velocity (km/sec) to kick relevant surrounding gas particle.
#PB_BH_KIN_KICK_RADIALLY_OUTWARD_FROM_BH  # Kick gas particle in direction radially away from BH.
#
##PB_BH_KIN_MOMENTUM_DRIVEN             # Momentum-driven AGN wind prescription.
##PB_BH_KIN_ISOTROPIC_WIND              # Isotropic (spherically-symmetric direction) wind velocity kick.
#
##PB_CHECK_SWALLOW_PROBABILITY          # Print out gas particle swallowing probability (SWALLOWGAS must be ON).
##PB_OUTPUT_SINGLE_BH                   # Output gas properties used for subgrid BH computation (works only for ONE BH).
#
##PB_BH_HSML_PREVENT_HOLE             # Prevent expansion of Hole around BH using h_sml pattern of gas neighbors.
##PB_BH_CHECK_HOLE_FIND_NGB_DIST=4.0  # Multiplication factor of BH smoothing length to search neighbors for hole detection.
##PB_BH_CHECK_HOLE_RATIO_LIMIT=1.7    # Smoothing Length Ratio to check existence of Hole.
#
##PB_PRINT_PARTICLE_STAR_FORM         # Print some information of Star-Forming Gas Particle of given ID.
##PB_PRINT_PARTICLE_ID=3221246464     # ID of Gas Particle to be printed. Large Integer because it has spawned stars.


#-------------------------------------- Viscous gas treatment
#NAVIERSTOKES            # Braginskii-Spitzer parametrization of the shear viscosity: mu = f x T^{5/2}
#NAVIERSTOKES_CONSTANT   # Shear viscosity set constant for all gas particles
#NAVIERSTOKES_BULK       # Bulk viscosity set constant for all gas particles. To run with bulk visocity only one has to set shear viscosity to zero in the parameterfile.
#OUTPUTSTRESS            # Outputs diagonal and offdiagonal components of viscous shear stress tensor
#OUTPUTBULKSTRESS        # Outputs viscous bulk stress tensor
#OUTPUTSHEARCOEFF        # Outputs variable shear viscosity coefficient in internal code units


#-------------------------------------------- Things for special behaviour
#TWOPOINT_ON_OUTPUT
#POWERSPEC_ON_OUTPUT
#POWERSPEC_ON_OUTPUT_EACH_TYPE
#DO_NOT_CREATE_STAR_PARTICLES
#NOTEST_FOR_IDUNIQUENESS
#SNIA_HEATING
#FIXEDTIMEINFIRSTPHASE=1000.0
#FIX_PATHSCALE_MPI_STATUS_IGNORE_BUG
#NOTREEINRESTARTFILE               # tree is not saved in the restart file, a new domain decomposition is done when restarting
#MPISENDRECV_SIZELIMIT=100
#MPISENDRECV_CHECKSUM
#NOGRAVITY
#NOACCEL
#NOISMPRESSURE
#NOVISCOSITYLIMITER
#NOTREERND
#NOTYPEPREFIX_FFTW
#COMPUTE_POTENTIAL_ENERGY
#LONGIDS
#ENLARGE_DYNAMIC_RANGE_IN_TIME  # NOT TESTED !!!
#ASSIGN_NEW_IDS
#INHOMOG_GASDISTR_HINT         # if the gas is distributed very different from collisionless particles, this can helps to avoid problems in the domain decomposition
#LONG_X=140
#LONG_Y=1
#LONG_Z=1
#SPH_BND_PARTICLES
#SPH_BND_PARTICLES_ALLOW_CONDUCTION
#SPH_BND_PARTICLES_ALLOW_DRIFT
#NEW_RATES                     # switches in updated cooling rates from Naoki
#RADIATIVE_RATES               # used in non-equilibrium chemistry model
#READ_HSML                     # reads hsml from IC file
#ADAPTIVE_GRAVSOFT_FORGAS      # allows variable softening length for gas particles
#ADAPTIVE_GRAVSOFT_FORGAS_HSML # this sets the gravitational softening for SPH particles equal to the SPH smoothing (requires ADAPTIVE_GRAVSOFT_FORGAS)
#GENERATE_GAS_IN_ICS
#NEUTRINOS                     # Option for special integration of light neutrino species
#OMIT_NEUTRINOS_IN_SNAPS
#KSPACE_NEUTRINOS             #Fourier-space integration of neutrinos
#KSPACE_NEUTRINOS_2           #Improved Fourier-space integration of neutrinos from Ali-Haimoud & Bird 2013.
#INCLUDE_RADIATION
#NO_UTHERM_IN_IC_FILE
#DONOTUSENODELIST
#MAXHSML

#--------------------------------------- Time integration options
#NOSTOP_WHEN_BELOW_MINTIMESTEP
#NOWINDTIMESTEPPING            # Disable wind reducing timestep (not recommended)
#FORCE_EQUAL_TIMESTEPS

#--------------------------------------- Output/Input options
#OUTPUTPOTENTIAL
#OUTPUT_LONGRANGE_POTENTIAL
#RECOMPUTE_POTENTIAL_ON_OUTPUT # update potential every output even it EVALPOTENTIAL is set
#OUTPUTACCELERATION
#OUTPUTCHANGEOFENTROPY
#OUTPUT_DIV_CURL
#OUTPUT_VORTICITY              # outputs the vorticity vector
#OUTPUTTIMESTEP
#OUTPUTCOOLRATE                # outputs cooling rate, and conduction rate if enabled
#HAVE_HDF5                     # needed when HDF5 I/O support is desired
#OUTPUTDENSNORM
#XXLINFO                       # Enables additional output for viscosityand bfield

#--------------------------------------- Testing and Debugging options
#FORCETEST=0.1
#DEBUG                     # enables core-dumps and FPU exceptions
#PARTICLE_DEBUG            # auxiliary communication of IDs
#PAUSE_RUN_TO_ATTACH_DEBUGGER=-1 # if defined to >0, GADGET will print PIDs of MPI processes and wait for a debugger to attach (see Python/debug.py); if <0, will also require GADGET_PAUSE_RUN_TO_ATTACH_DEBUGGER environment variable to be set.
#CHECKSUM_DEBUG
#DISABLE_MEMORY_MANAGER # if undefined (default), use GADGET own memory manager. if defined to 1, use malloc. if defined to 2, use calloc.

#--------------------------------------- Static NFW Potential
#STATICNFW
#NFW_C=12
#NFW_M200=100.0
#NFW_Eps=0.01
#NFW_DARKFRACTION=0.87
#NFW_BOXCENTERED

#--------------------------------------- Static Isothermal Potential
#STATICISO
#ISO_M200=95.21
#ISO_R200=160.0
#ISO_Eps=0.1
#ISO_FRACTION=0.9

#--------------------------------------- Growing Disk Potential
#GROWING_DISK_POTENTIAL

#--------------------------------------- Disk Potential
#DISKPOT

#--------------------------------------- Static unit Plummer sphere (G=M=a=1)
#STATICPLUMMER

#--------------------------------------- Static Hernquist Potential
#STATICHQ
#HQ_M200=95.2401
#HQ_C=9.0
#HQ_DARKFRACTION=0.9


#--------------------------------------- Static Brandt Potential
#STATICBRANDT
#BRANDT_OmegaBr=0.5
#BRANDT_R0=2.0


#--------------------------------------- Thermal conduction
#CONDUCTION
#CONDUCTION_CONSTANT
#CONDUCTION_SATURATION
#CONDUCTION_INCLUDEMAGNETIC                   # Main switch for anisotropic (including magnetic field) thermal conduction
#CONDUCTION_INCLUDEMAGNETIC_EASY              # Simplified version, not recommended
#CONDUCTION_INCLUDEMAGNETIC_ISOTROPISED       # Isotropic version for cases with very strong anisotropies
#CONDUCTION_INCLUDEMAGNETIC_PERPENDICULAR     # Correct treatment of conduction in presence of very weak magnetic fields

#--------------------------------------- Dark energy
#DARKENERGY # Enables Dark Energy
#TIMEDEPDE  # read w(z) from a DE file
#RESCALEVINI # rescale v_ini in read_ic / read_ic_cluster
#EXTERNALHUBBLE # reads the hubble function from the DE file
#TIMEDEPGRAV # resacles H and G according to DE model
#DARKENERGY_DEBUG # enable writing of drift/kick table

#--------------------------------------- SPH turbulence on kernel-scale
#JD_VTURB				    # Compute vrms, vblk
#JD_DECOMPOSE_VTURB         # Decompose vrms into vrad and vtan
#JD_RELAX_CLUSTERS          # keep U=U(t=t0) and set Vel=0 before every snapdump
#JD_DPP				        # Compute Reacceleration Coefficient Dpp/p^2, needs -DMAGNETIC -DJD_VTURB
#JD_DPPONSNAPSHOTONLY	    # Compute Dpp ONLY for the snapshot, not for every timestep
#KD_RESTRICT_NEIGHBOURS

#--------------------------------------- Real Cosmic Rays
#LMB_SPECTRAL_CRs=1				# Number of energy bins for CRs
#LMB_SPECTRAL_CRs_SEED				# enables seed CRs

#--------------------------------------- SPH viscosity options
#CONVENTIONAL_VISCOSITY     # enables the old viscosity
#TIME_DEP_ART_VISC          # Enables time dependend viscosity
#HIGH_ART_VISC_START        # Start with high rather than low viscosity
#ARTIFICIAL_CONDUCTIVITY    # enables Price-Monaghan artificial conductivity
#TIME_DEP_ART_COND          # Time dependent artificial conductivity scheme

#--------------------------------------- Magnetic Field options
#MAGNETIC                   # Turns on B Field (including induction eqn)

#....................................... Force equation stuff
#MU0_UNITY                  # Sets \mu_0 to unity

#....................................... Smoothing Options
#BSMOOTH_BND

#....................................... Artificial magnetic dissipation options
#TIME_DEP_MAGN_DISP         # Enables time dependent coefficients
#HIGH_MAGN_DISP_START       # Starts from high coefficient

#....................................... DivB cleaning options
#DIVBCLEANING_DEDNER        # Turns on hyp/par cleaning (Dedner 2002)
#SMOOTH_PHI                 # Turns on smoothing of Phi

# DivBcleaningParabolicSigma = 2
# DivBcleaningHyperbolicSigma = 1
# DivBcleaningQ = 0.5

#....................................... magnetic diffusion options
#MAGNETIC_DIFFUSION         # Turns on magnetic diffusion
#MAGNETIC_DIFFUSION_LIMIT   # Limits transport distance for B
#MAGNETIC_DIFFUSION_HEAT    # Converts diffuesd B field into internal energy

#....................................... Debugging stuff
#MAGNETIC_STATISTICS        # Outputs in statistics file for magnetic quantities
#DBOUTPUT                   # Writes dB/dt into snapshot
#OUTPUT_ROTB                # Writes rotB into snapshots
#OUTPUT_SROTB               # Writes smoothed rotB into snapshot

#....................................... Initil condition stuff
#MAGNETIC_SN_SEEDING        # Supernova dipole seeding of magnetic energy. Requires enabled SFR.
#BINISET                    # Allows to set Bx,By,Bz in parameter file

#--------------------------------------- Glass making/ 2nd-order initial conditions
#MAKEGLASS

#--------------------------------------- Raditive Transfer
#RADTRANSFER
#RADTRANSFER_FLUXLIMITER
#RT_COOLING_PHOTOHEATING
#RT_RAD_PRESSURE
#HYDROGEN_ONLY

#--------------------------------------- Fine-grained phase space structure analysis
#GDE_TYPES=2+4+8+16+32        #track GDE for these types
#GDE_BIGFLOAT=0               #extended floating point precision -> 0: hpa lib 1: ttmath lib
#GDE_LEAN                     #lean version of GDE

#-------------------------- multiple regime (rare and frequent) self-interacting dark matter (mSIDM)
# This implementation was introduced in Fischer et al. 2021a. The parameters
# FSIDM_CrossSectionPerMass_in_cgs and RSIDM_CrossSectionPerMass_in_cgs are in terms of the
# momentum transfer cross-section as given in the corresponding publication. For isotropic
# scattering, this implies values that are half as large as the one commonly given in the
# literature. From a particle physics perspective, it is weird to use this definition for rSIDM.
# So be careful!
# Self-interactions are only implemented for PartType1 and require equal DM particle masses.
# If you are interested in using the implementation, write to mfischer@usm.lmu.de
# More information can be found in:
# - Fischer et al. 2021a (https://arxiv.org/abs/2012.10277)
# - Fischer et al. 2021b (https://arxiv.org/abs/2109.10035)
# - Fischer et al. 2022  (https://arxiv.org/abs/2205.02243)

#fSIDM                           # enable fSIDM, works only with three dimensions
#rSIDM                           # enable rSIDM, works only with three dimensions

#rSIDM_DISSIPATION               # enables dissipative scattering for isotropic cross-section
#mSIDM_VDEP0                     # enbales velocity-dependent scattering, model 0
#mSIDM_VDEP_MV                   # enbales velocity-dependent scattering, moeller viscosity
#mSIDM_VDEP_RV                   # enbales velocity-dependent scattering, rutherford viscosity
#mSIDM_UNEQUALMASS                # activates scattering for unequal masses of the physical particles
#mSIDM_KERNEL_TOPHAT             # choose one of the kernels
#mSIDM_KERNEL_SPLINE
#mSIDM_KERNEL_QUINTIC
#mSIDM_KERNEL_WENDLAND_C4
#mSIDM_KERNEL_WENDLAND_C6

#mSIDM_TIMESTEP                  # activates mSIDM time step
#mSIDM_VMAX                      # uses maximum velocity a particles sees for time step
#mSIDM_VMAX_PARAM                # activate if the inital estimate for the maximum velocity should be set by a parameter
#mSIDM_SANGLE90                  # use scattering angle that is smaller than 90 degree
#fSIDM_NORANDCOMP                # diablese random component of scattering,
                                 # needed for special test problem
#mSIDM_ID0SPECIALTSTEP           # special time step for id 0
#rSIDM_SCATTERCOUNT              # counts the number of scattering events, used to test implementation
#mSIDM_PRINTSCATTERS             # prints information about individual scatters

#mSIDM_DEBUG
#mSIDM_IGNOREWARNING             # prevents stopp on warning
#mSIDM_NEWPARALLEL               # uses new parallelisation
#mSIDM_OPENMP                    # activates openmp for SIDM
#mSIDM_DOACTIVEONCE              # avoids that active-active pairs are considered twice
#mSIDM_FASTMODE                  # only use it if you know what you are doing

#NODELISTLENGTH_PXP=4096       # for SIDM this should be enabled
#NODELISTLENGTH_default=8        # for SIDM this should be enabled

#---------------------------------------- ASIDM CORE
# aSIDM                              # SWITCH FOR TURNING ON/OFF ASIDM CODE

# aSIDM_USE_GRID                     # Method for interpolation. Uses a uniform grid in x, log grid in velocity.
# aSIDM_USE_ZSLICE                   # Method for interpolation. Uses a uniform grid in theta, log grid in velocity.

# aSIDM_SCATTER_ONCE                 # particles scatter only once. Used for testing the angular pdf
# aSIDM_DEBUG                        # print out additional information
# aSIDM_PRINT_OUT_SPLINES            # print out sigma(v) and theta(v,x) to file, for testing
# aSIDM_SAMPLE_THETA=42.42           # Sample from the supplied pdf at given velocty. Used for testing the pdf algorithm
# aSIDM_USE_CUTOFF                   # Use Cutoffs for the scattering angle. ASIDM_cutoff_LO / ASIDM_cutoff_HI are defined in the parameterfile. 
# aSIDM_NUM_VAR=1                    # Numbers of parameters that the current model has. All of type double. EXCLUDING velocity.

#---------------------------------------- ASIDM FUNCTIONS
# aSIDM_FUNC_CONSTANT                # Constant (isotropic) cross section. Has 1 parameter: (sigma_0)
# aSIDM_FUNC_RUTHERFORD              # Rutherford cross section. Has 2 parameters: (sigma_0, w)
# aSIDM_FUNC_KVI                     # KVI cross section. Has 1 parameter: (sigma_0)
# aSIDM_FUNC_CUTOFF_DIFF_SYM         #
# aSIDM_FUNC_MOLLER                  # Moller cross section. Has 2 parameters: (sigma_0, w)
# aSIDM_FUNC_PSCAN                   # 

#---------------------------------------- ASIDM IO
# aSIDM_USE_FILE                     # If enabled, read differential and total cross section from file defined in parameterfile.
# aSIDM_EXPORT_FILE                  # If enabled, will export the current analytical model to file in correct formatting.

#-------------------------- multiple regime (rare and frequent) interacting dark matter (mIDM)
# This implementation will be introduced in Fischer et al. 2024. The parameters
# FSIDM_CrossSectionPerMass_in_cgs and RSIDM_CrossSectionPerMass_in_cgs are in terms of the
# momentum transfer cross-section as given in the corresponding publication. For isotropic
# scattering, this implies values that are half as large as the one commonly given in the
# literature. From a particle physics perspective, it is weird to use this definition for rSIDM.
# So be careful!

#fIDM                            # enable fIDM, works only with three dimensions
#rIDM                            # enable rIDM, works only with three dimensions

#mIDM_VDEP0                      # enbales velocity-dependent scattering, model 0
#mIDM_VDEP_MV                   # enbales velocity-dependent scattering, moeller viscosity
#mIDM_VDEP_RV                   # enbales velocity-dependent scattering, rutherford viscosity
#mIDM_UNEQUALMASS                # activates scattering for unequal masses of the physical particles
#mIDM_KERNEL_TOPHAT              # choose one of the kernels
#mIDM_KERNEL_SPLINE
#mIDM_KERNEL_QUINTIC
#mIDM_KERNEL_WENDLAND_C4
#mIDM_KERNEL_WENDLAND_C6

#mIDM_VCUT                       # activates upper limit on the velocity of the virtual particle
#mIDM_TIMESTEP                   # activates mSIDM time step
#mIDM_VMAX                       # uses maximum velocity a particles sees for time step
#mIDM_VMAX_PARAM                 # activate if the inital estimate for the maximum velocity should be set by a parameter
#mIDM_SANGLE90                   # use scattering angle that is smaller than 90 degree
#fIDM_NORANDCOMP                 # diablese random component of scattering,
                                 # needed for special test problem
#mIDM_ID0SPECIALTSTEP            # special time step for id 0
#rIDM_SCATTERCOUNT               # counts the number of scattering events, used to test implementation
#mIDM_PRINTSCATTERS              # prints information about individual scatters

#mIDM_DEBUG
#mIDM_IGNOREWARNING              # prevents stopp on warning
#mIDM_LOCALHSMLRESCALING         # rescaling of kernel size to reduce number of interactions
#mIDM_NEWPARALLEL                # uses new parallelisation
#mIDM_OPENMP                     # activates openmp for IDM
#mIDM_DOACTIVEONCE               # avoids that active-active pairs are considered twice
#mIDM_FASTMODE                   # only use it if you know what you are doing

#NODELISTLENGTH_PXP=4096         # for IDM this should be enabled
#NODELISTLENGTH_default=8        # for IDM this should be enabled

#---------------------------------------- spherical boundary
#SPHERICAL_BOUNDARY

#---------------------------------------- analytic potentials
#ANALYTIC_POTENTIALS

#---------------------------------------- nonequilibrium proimodal chemisitry
#NONEQUILIBRIUM
#CHEMISTRY
#CMB
#RADIATION

#---------------------------------------- Cosmic Rays (Martin)
#NUMCRPOP=5                # Number of CR populations: Max is 6

#--------------------------------------- Matteo Nori (April 2017): Axion w/ SPH Madelung formalism

#AXION_DM
#GAMMA_AXION=2

# ONLY_APPROACHING:
# disable the Quantum Pressure SPH acceleration contibution for receding particle couples.

# GAMMA_AXION :
# sets the gamma exponent of the Equation of State for Axions.
# Default is 0 -> no self-interaction (aka pressure)

#--------------------------------------- Voronoi based SPH
#GAMMA=5.0/3.0
#SHIFT_BY_HALF_BOX

#--------------------------------------- degenerate equation of state
#WAKEUP=4.0           # allows 2 timestep bins within kernel

#-------------------------------------- Test 4 Christian
#GAMMA=1

#-------------------------------------- Simple turbulence test
#GAMMA=1.01

#AB_TURB
#TURB_DRIVING

#--------------------------------------- Luca's model

#LT_METAL_COOLING           # METAL COOLING option
#LT_METAL_COOLING_on_SMOOTH_Z
#LT_METAL_COOLING_WAL

#LT_SMOOTH_Z
#LT_SMOOTH_ALLMETALS
#LT_SMOOTH_SIZE
#LT_SMOOTH_NGB
#LT_SMOOTHZ_IN_IMF_SWITCH

#LT_SMOOTH_XCLD

#....................................

#LT_STARBURSTS

#....................................# STELLAR EVOLUTION options
#LT_STELLAREVOLUTION        # enable stellar evolution
#LT_NMet=9                  # number of species

#LT_PM_LIFETIMES            # use Padovani&matteucci 1993 lifetimes
#LT_MM_LIFETIMES           # use Maeder&Menet 1989 lifetimes

#LT_STARS_GUESSHSML

#LT_STOCHASTIC_IRA

#LT_LOCAL_IRA

#LT_TEMP_THRESH_FOR_MULTIPHASE

#LT_WIND_VELOCITY=500.0   # set the winds' velocity in km/s
#LT_HYDROWINDS
#LT_DECOUPLE_POSTWINDS_FROM_SF

#LT_EJECTA_IN_HOTPHASE
#LT_SNegy_IN_HOTPHASE
#LT_HOT_EJECTA
#LT_HOT_WINDS

#.....................................# Other physics options
#LT_TRACK_WINDS

#LT_USE_TOP_HAT_WEIGHT
#LT_USE_TOP_HAT_WEIGHT_STRICT
#LT_USE_SOLIDANGLE_WEIGHT

#LT_DONTUSE_DENSITY_in_WEIGHT

#.....................................#

#LT_ZAGE
#LT_ZAGE_LLV

#.....................................# logging/debug options
#LT_SEv_INFO                 # infos about enrichment
#LT_SEv_INFO_DETAILS_onSPREAD
#LT_SEv_INFO_DETAILS
#LT_EXTEGY_INFO              # infos about energy
#LT_SEvDbg
#LT_TRACK_CONTRIBUTES
#LT_Nbits=8
#LT_power10_Nbits=2

#---------------------------------------------

#UM_CHEMISTRY        #<<<<<<< enable met/HD non-eq. chemistry

#UM_METAL_COOLING    #<<<<<<< enable met cooling only
#UM_H_MET_IMPACTS
#UM_e_MET_IMPACTS
#UM_ENABLE_CII_COOLING
#UM_ENABLE_SiII_COOLING
#UM_ENABLE_OI_COOLING
#UM_ENABLE_FeII_COOLING
#UM_WIND_DELAYTIME
#UM_CUT_MOLECULES

# NB:
# switch off UM_CHEMISTRY (for non-eq cooling) and use
# UM_METAL_COOLING + UM_MET_IN_LT_COOLING if you want to include low T met. cooling in Luca's  part only and neglect the non-eq options.

#UM_MET_IN_NONEQ_COOLING
#UM_MET_IN_LT_COOLING
#UM_HD_COOLING
#UM_NEW_RATES
#UM_NEW_RATES_HG97
#UM_CHEMISTRY_INISET

##Some other possibilities to initialize the metals..
#UM_CHECK
#
#	UM_CHEMISTRY: is the main opt;
#	enables um_chemistry when CHEMISTRY is not defined
#	UM_METAL_COOLING:
#	enables low T metal cooling in cooling.c/metal_cooling.c
#	(use with && UM_MET/NONEQ_LT_COOLING and/or UM_MET_IN_NONEQ_COOLING)
#	UM_H_MET_IMPACTS:
#	enables line cooling due to H-impact excitations with metals.
#	UM_e_MET_IMPACTS:
#	enables line cooling due to e-impact excitations with metals.
#	Enable different kind of cooling with:
#            UM_ENABLE_CII_COOLING
#            UM_ENABLE_SiII_COOLING
#            UM_ENABLE_OI_COOLING
#            UM_ENABLE_FeII_COOLING
# 	UM_MET_IN_LT_COOLING:
#	adds low T metal cooling fct in cooling.c
#       UM_MET_IN_NONEQ_COOLING:
# 	adds low T metal cooling in chemistry_noneq.c
#       UM_MET_NONEQ_CORRECTIONS:
#	performs corrections in the non-equilibrium stuff
#	when coupled with metals (UM_MET_IN_NONEQ_COOLING + LT_METAL_COOLING)
#	UM_HD_COOLING
#	enable HD cooling
#	UM_H2plus_COOLING
#	enable H2+ cooling
#	UM_NEW_RATES
#	updated rates
#	UM_NEW_RATES_HG97
#	enable Hui&Gnedin case B recombination rates (for high density gas)
#	UM_CHEMISTRY_SETIN
#	set up chemical composition when specified in the parameter file
#	UM_CHECK:
#	just to make some check on the run

###############################################################################
#
# at compile-time. From the list below, please activate/deactivate the
# options that apply to your run. If you modify any of these options,
# make sure that you recompile the whole code by typing "make clean;
# make".
#
# Main code options:
#
#     These affect the physical model that is simulated.
#
#     - PERIODIC:   Set this if you want to have periodic boundary conditions.
#     - COOLING:    This enables radiative cooling and heating. It also enables
#                   an external UV background which is read from a file.
#     - SFR:        This enables star formation using an effective multiphase
#                   models. This option requires cooling.
#     - METALS:     This model activates the tracking of enrichment in gas and
#                   stars. Note that metal-line cooling is not included yet.
#     - STELLARAGE: This stores the formation redshift of each star particle.
#     - WINDS:      This activates galactic winds. Requires star formation.
#     - ISOTROPICWINDS: This makes the wind isotropic. If not set the wind is
#                       spawned in an axial way. Requires winds to be activated.
#     - NOGRVITY:  This switches off gravity. Makes only sense for pure
#                   SPH simulations in non-expanding space.
#
# Options for SPH:
#
#     - NOFIXEDMASSINKERNEL:  If set, the number of SPH particles in the kernel
#                             is kept constant instead of the mass.
#     - NOGRADHSML:           If actived, an equation of motion without grad(h)
#                             terms is used.
#            Note: To have the default "entropy"-formulation of SPH (Springel &
#                  Hernquist), the switches NOFIXEDMASSINKERNEL and NOGRADHSML
#                  should *not* be set.
#     - NOVISCOSITYLIMITER:   If this is set, there is no explicit upper limit
#                             on the viscosity that tries to prevent particle
#                             'reflection' in case of poor timestepping.
#
# Numerical options:
#
#     - PMGRID:     This enables the TreePM method, i.e. the long-range force
#                   is computed with a PM-algoritthm, and the short range force
#                   with the tree. The parameter has to be set to the size of the
#                   mesh that should be used, (e.g. 64, 96, 128, etc). The mesh
#                   dimensions need not necessarily be a power of two.
#                   Note: If the simulation is not in a periodic box, then a FFT
#                   method for vacuum boundaries is employed, using a mesh with
#                   dimension twice that specified by PMGRID.
#     - PLACEHIGHRESREGION: If this option is set (will only work together
#                   with PMGRID), then the long range force is computed in two
#                   stages: One Fourier-grid is used to cover the whole simulation
#                   volume, allowing the computation of the large-scale force.
#                   A second Fourier mesh is placed on the region occupied by
#                   "high-resolution" particles, allowing the computation of an
#                   intermediate scale force. Finally, the force on very small
#                   scales is supplemented by the tree. This procedure can be useful
#                   for "zoom-simulations", where the majority of particles (the
#                   high-res particles) are occupying only a small fraction of the
#                   volume. To activate this option, the parameter needs to be set
#                   to an integer that encodes the particle types that represent the
#                   high-res particles in the form of a bit mask. For example, if
#                   types 0, 1, and 4 form the high-res particles, set the parameter
#                   to PLACEHIGHRESREGION=1+2+16. The spatial region covered by the
#                   high-res grid is determined automatically from the initial
#                   conditions. Note: If a periodic box is used, the high-res zone
#                   may not intersect the box boundaries.
#     - ENLARGEREGION: The spatial region covered by the high-res zone has a fixed
#                   size during the simulation, which initially is set to the
#                   smallest region that encompasses all high-res particles. By
#                   setting this parameter to a value larger than one, the high-res
#                   region can be expanded. For example, setting it to 1.4 will
#                   enlarge its side-length by 40% (it remains centered on the
#                   high-res particles). Hence, with such a setting, the high-res
#                   region may expand or move by a limited amount. In addition,
#                   the code is able to continue even if high-res particles
#                   leave the initial high-res grid. In this case, the code will
#                   update the size and position of the grid that is placed onto
#                   the high-resolution region automatically. To prevent that this
#                   potentially happens every single PM step, one should nevertheless
#                   assign a value slightly larger than 1 to ENLARGEREGION.
#     - DOUBLEPRECISION: This makes the code store and compute internal
#                        particle data in double precision. Note that output
#                        files are nevertheless written by converting to single
#                        precision.
#     - NOTREERND:       If this is not set, the tree construction will succeed
#                        even when there are a few particles at identical
#                        locations. This is done by `rerouting' particles once
#                        the node-size has fallen below 1.0e-3 of the softening
#                        length. When this option is activated, this will be
#                        surpressed and the tree construction will always fail
#                        if there are particles at extremely close coordinates.
#     - NOSTOP_WHEN_BELOW_MINTIMESTEP: If this is activated, the code will not
#                        terminate when the timestep falls below the value of
#                        MinSizeTimestep specified in the parameterfile. This
#                        is useful for runs where one wants to enforce a
#                        constant timestep for all particles. This can be done
#                        by activating this option, and by setting Min- and
#                        MaxSizeTimestep to an equal value.
#     - PSEUDOSYMMETRIC: When this option is set, the code will try to "anticipate"
#                        timestep changes by extrapolating the change of the
#                        acceleration into the future. This in general improves the
#                        long-term integration behaviour of periodic orbits.
# - LONG_X/Y/Z:
#     These options can be used together with PERIODIC and NOGRAVITY only.
#     When set, the options define numerical factors that can be used to
#     distorts the periodic simulation cube into a parallelepiped of
#     arbitrary aspect ratio. This can be useful for idealized SPH tests.
#
# - TWODIMS:
#     This effectively switches of one dimension in SPH, i.e. the code
#     follows only 2d hydrodynamics in the xy-, yz-, or xz-plane. This
#     only works with NOGRAVITY, and if all coordinates of the third
#     axis are exactly equal. Can be useful for idealized SPH tests.
#
# - SPH_BND_PARTICLES:
#     If this is set, particles with a particle-ID equal to zero do not
#     receive any SPH acceleration. This can be useful for idealized
#     SPH tests, where these particles represent fixed "walls".
#
#
# Architecture options:
#
#     - T3E:       The code assumes that sizeof(int)=4 holds. A few machines
#                  (like Cray T3E) have sizeof(int)=8. In this case, set the
#                  T3E flag.
#     - NOTYPEPREFIX_FFTW: If this is set, the fftw-header/libraries are accessed
#                  without type prefix (adopting whatever was chosen as default at compile
#                  of fftw). Otherwise, the type prefix 'd' for double is used.
#
# Output options:
#
#     - OUTPUTPOTENTIAL: This will force the code to compute gravitational
#                        potentials for all particles each time a snapshot file
#                        is generated. This values are then included in the
#                        snapshot file. Note that the computation of the
#                        values of the potential costs additional time.
#     - OUTPUTACCELERATION: This will include the physical acceleration of
#                        each particle in snapshot files.
#     - OUTPUTCHANGEOFENTROPY: This will include the rate of change of entropy
#                        of gas particles in snapshot files.
#     - OUTPUTTIMESTEP:  This will include an output of the timesteps actually
#                        taken by each particle.
#
# Debugging/testing options:
#
#     - FORCETEST:       This can be set to check the force accuracy of the
#                        code. The option needs to be set to a number between
#                        0 and 1 (e.g. 0.01), which is taken to specify a
#                        random fraction of particles for which at each
#                        timestep forces by direct summation are computed. The
#                        normal tree-forces and the "correct" direct summation
#                        forces are collected in a file. Note that the
#                        simulation itself is unaffected by this option, but it
#                        will of course run much(!) slower
#                        if FORCETEST*NumPart*NumPart >> NumPart. Note: Particle
#                        IDs must be set to numbers >=1 for this to work.
#
###############################################################################




# - SOFTDOUBLEDOUBLE         when this is set, a software implementation of
#                            128bit double-double addition is used, implemented as a c++ class.
#                            Hence, this option requires compilation with a c++ compiler
#

#     - QUICK_LYALPHA:   This only works for cosmological simulations in periodic boxes
#                        with COOLING & SFR. (WINDS, METALS should be deselected).
#                        It will simply convert all gas particles above overdensity
#                        CritPhysOverdensity and with Temperature below 10^5 K to stars.
#                        This should still leave the Ly-Alpha forest largely unaffected,
#                        but should be faster. It is recommended to set GENERATIONS equal
#                        to 1 for maximum speed-up.
#
#     - TIDALTENSOR:     Calculates the tidal tensor for each particle.

##################################################################################
#
#  Options for RT:
#
#  - RADTRANSFER        main switch; RT equation solved using the Conjugate Gradient iterative method
#
#  - RADTRANSFER_FLUXLIMITER	intorduces a flux limiter, so that the Ifront speed does not exceed c
#
#  - RADTRANSFER_MODIFY_EDDINGTON_TENSOR	modifies the Eddington tensor to the fully anisotropic version
#
#  - RT_COOLING_PHOTOHEATING	includes photoheating and cooling
#
#  - HYDROGEN_ONLY              sets hydrogen fraction to 1.0
#
#  - RT_PRINT_ET                outputs the eddington tensor (used for diagnostics)
#
####################################################################################
#
#  Overview of options added for fine-grained phase-space analysis: (Mark)
#
#  * Fine-grained phase space structure analysis
#   - CAUSTIC_FINDER=2+4+8+16+32
#   - ANNIHILATION_RADIATION
####################################################################################
