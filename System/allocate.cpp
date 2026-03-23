/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @author GADGET-development team, led by Volker Springel and Klaus Dolag.
 *
 * @section LICENSE
 * Copyright (c) 2016, Volker Springel, Klaus Dolag, and all contributing authors
 * (see change logs). All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Received source code may be modified and used as convenient.
 *
 * 2. Redistributions of source code or in binary form is only possible with
 *    explicit agreement of the copyright holders.
 *
 * 3. Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *
 * 4. Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *
 * 5. Neither the name of the copyright holder nor the names of its
 *    contributors may be used to endorse or promote products derived from this
 *    software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF  MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE  USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 *
 */
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "../CodeBase/allvars.hpp"
#include "../CodeBase/proto.hpp"
#ifdef ACC
#include "../OpenACC/gpuallvars_branch.hpp"
#endif // ACC

/**
 * @brief Allocates memory for particle storage and other data structures.
 *
 * This function allocates memory for particle storage, including both collisionless and SPH particles.
 * It also allocates memory for other data structures like the ordered binary tree of the timeline.
 */
void allocate_memory(void)
{
    size_t bytes;
    double bytes_tot = 0;
    int NTaskTimesThreads;

    NTaskTimesThreads = maxThreads * NTask;

    Exportflag = (int *)mymalloc("Exportflag", NTaskTimesThreads * sizeof(int));
    Exportindex = (int *)mymalloc("Exportindex", NTaskTimesThreads * sizeof(int));
    Exportnodecount = (int *)mymalloc("Exportnodecount", NTaskTimesThreads * sizeof(int));

    Send_count = (int *)mymalloc("Send_count", sizeof(int) * NTask);
    Send_offset = (int *)mymalloc("Send_offset", sizeof(int) * NTask);
    Recv_count = (int *)mymalloc("Recv_count", sizeof(int) * NTask);
    Recv_offset = (int *)mymalloc("Recv_offset", sizeof(int) * NTask);

    VERBOSE(2, "Max number of particles per task: %llu\n", (unsigned long long)All.MaxPart);

    ProcessedFlag = (unsigned char *)mymalloc("ProcessedFlag", bytes = All.MaxPart * sizeof(unsigned char));
    bytes_tot += bytes;

    NextActiveParticle = (int *)mymalloc("NextActiveParticle", bytes = All.MaxPart * sizeof(int));
    bytes_tot += bytes;

#ifdef _OPENMP
#ifdef ACC_OPENMP
#warning "calling allocateAPL"
    printf("before call to allocate APL\n");
    allocateAPL();
    bytes = All.MaxPart * sizeof(int);
    bytes_tot += bytes;
#else // ACC_OPENMP
    ActiveParticleList = (int *)mymalloc("ActiveParticleList", bytes = All.MaxPart * sizeof(int));
    bytes_tot += bytes;
#endif // ACC_OPENMP
#endif // _OPENMP

    NextInTimeBin = (int *)mymalloc("NextInTimeBin", bytes = All.MaxPart * sizeof(int));
    bytes_tot += bytes;

    PrevInTimeBin = (int *)mymalloc("PrevInTimeBin", bytes = All.MaxPart * sizeof(int));
    bytes_tot += bytes;

    if (All.MaxPart > 0)
    {
        if (!(P = (struct particle_data *)mymalloc("P", bytes = All.MaxPart * sizeof(struct particle_data))))
        {
            ENDRUN_ANY("failed to allocate memory for `P' (%g MB).\n", bytes / (1024.0 * 1024.0));
        }
        bytes_tot += bytes;

        VERBOSE(2, "\nAllocated %g MByte for particle storage.\n\n", bytes_tot / (1024.0 * 1024.0));
    }

    if (All.MaxPartSph > 0)
    {
        bytes_tot = 0;

        if (!(SphP = (struct sph_particle_data *)mymalloc("SphP",
                                                          bytes = All.MaxPartSph * sizeof(struct sph_particle_data))))
        {
            ENDRUN_ANY("failed to allocate memory for `SphP' (%g MB).\n", bytes / (1024.0 * 1024.0));
        }
        bytes_tot += bytes;

#ifdef AR_SOA_LITE // with dictionary this will became automatic
        AR_ALLOC(SphPSoa.wakeup, short int, All.MaxPartSph, bytes_tot);
#endif // AR_SOA_LITE

        N_ToWakeUp = 0;
        ToWakeupList = (int *)mymalloc("WakeUpList", All.MaxPartSph * sizeof(int));

        VERBOSE(0, "Allocated %g MByte for storage of SPH data.\n\n", bytes_tot / (1024.0 * 1024.0));
    }

#ifdef AXION_DM
    if (All.MaxPartAx > 0)
    {
        bytes_tot = 0;

        if (!(AxP =
                  (struct ax_particle_data *)mymalloc("AxP", bytes = All.MaxPartAx * sizeof(struct ax_particle_data))))
        {
            ENDRUN_ANY("failed to allocate memory for `AxP' (%g MB).\n", bytes / (1024.0 * 1024.0));
        }
        bytes_tot += bytes;
        VERBOSE(2, "Allocated %g MByte for storage of AX data.\n\n", bytes_tot / (1024.0 * 1024.0));
    }
#endif // AXION_DM

#ifdef LT_STELLAREVOLUTION
    if (All.MaxPartMet > 0)
    {
        bytes_tot = 0;

        if (!(MetP = (struct met_particle_data *)mymalloc("MetP",
                                                          bytes = All.MaxPartMet * sizeof(struct met_particle_data))))
        {
            ENDRUN_ANY("failed to allocate memory for `MetP' (%g MB).\n", bytes / (1024.0 * 1024.0));
        }
        bytes_tot += bytes;

        VERBOSE(3, "Allocated %g MByte for storage of MET data.\n\n", bytes_tot / (1024.0 * 1024.0));
    }
#endif // LT_STELLAREVOLUTION

#ifdef CS_MODEL
    if (All.MaxPartStars > 0)
    {
        bytes_tot = 0;

        if (!(StarP = (struct star_particle_data *)mymalloc("StarP", bytes = All.MaxPartStars *
                                                                             sizeof(struct star_particle_data))))
        {
            ENDRUN_ANY("failed to allocate memory for `StarP' (%g MB).\n", bytes / (1024.0 * 1024.0));
        }
        bytes_tot += bytes;

        ENDRUN("Allocated %g MByte for storage of STAR data.\n\n", bytes_tot / (1024.0 * 1024.0));
    }
#endif // CS_MODEL

#ifdef BLACK_HOLES
    if (All.MaxPartBH > 0)
    {
        bytes_tot = 0;

        if (!(BHP =
                  (struct bh_particle_data *)mymalloc("BHP", bytes = All.MaxPartBH * sizeof(struct bh_particle_data))))
        {
            ENDRUN_ANY("failed to allocate memory for `BHP' (%g MB).\n", bytes / (1024.0 * 1024.0));
        }
        bytes_tot += bytes;
        VERBOSE(2, "Allocated %g MByte for storage of BH data.\n\n", bytes_tot / (1024.0 * 1024.0));
    }
#endif // BLACK_HOLES

#ifdef WRITE_KEY_FILES
    if (All.MaxPart > 0)
    {
        bytes_tot = 0;
        KeyIndex = (peanokey *)mymalloc("KeyIndex", bytes = All.MaxPart * sizeof(peanokey));
        bytes_tot += bytes;
        NPartPerKey = (int *)mymalloc("KeyNpart", bytes = All.MaxPart * sizeof(int));
        bytes_tot += bytes;
        PartKeyOffset = (int *)mymalloc("KeyOffset", bytes = All.MaxPart * sizeof(int));
        bytes_tot += bytes;
        VERBOSE(2, "Allocated %g MByte for storage of KEY data.\n\n", bytes_tot / (1024.0 * 1024.0));
    }
#endif // WRITE_KEY_FILES

    // TODO : (David) Find convenient location to destroy objects (i.e. deallocate memory)
#if GADGET_HYDRO == HYDRO_MFM
    eos = new AdiabaticEos<mfm_numdims>(MyFloat(GAMMA));
    fluxSolver = new FluxSolver<mfm_numdims>(eos);

#if MFM_SLOPE_LIMITER == LIMITER_NULL
    slopeLimiter = new SlopeLimiter_Null<mfm_numdims>();
#elif MFM_SLOPE_LIMITER == LIMITER_ZERO_SLOPES
    slopeLimiter = new SlopeLimiter_ZeroSlopes<mfm_numdims>();
#elif MFM_SLOPE_LIMITER == LIMITER_TVD_SCALAR
    slopeLimiter = new SlopeLimiter_TVDScalar<mfm_numdims>();
#elif MFM_SLOPE_LIMITER == LIMITER_SCALAR
    slopeLimiter = new SlopeLimiter_Scalar<mfm_numdims>();
#elif MFM_SLOPE_LIMITER == LIMITER_AREPO
    slopeLimiter = new SlopeLimiter_Arepo<mfm_numdims>();
#elif MFM_SLOPE_LIMITER == LIMITER_GIZMO
    slopeLimiter = new SlopeLimiter_Gizmo<mfm_numdims, SLOPE_LIMITER_TOLERANCE>();
#endif // MFM_SLOPE_LIMITER == ...

#if !defined(NO_PAIRWISE_LIMITER) || defined(PAIRWISE_SLOPE_LIMITER_GIZMO_CODE)
#ifdef PAIRWISE_SLOPE_LIMITER_GIZMO_CODE
#define USE_PAPER_VERSION 0
#else // PAIRWISE_SLOPE_LIMITER_GIZMO_CODE
#define USE_PAPER_VERSION 1
#endif // PAIRWISE_SLOPE_LIMITER_GIZMO_CODE
    pairwiseSlopeLimiter = new PairwiseSlopeLimiter_Gizmo<mfm_numdims, SLOPE_LIMITER_TOLERANCE, USE_PAPER_VERSION>;
#else // !defined(NO_PAIRWISE_LIMITER) || defined(PAIRWISE_SLOPE_LIMITER_GIZMO_CODE)
    pairwiseSlopeLimiter = new PairwiseSlopeLimiter_Null<mfm_numdims>;
#endif // !defined(NO_PAIRWISE_LIMITER) || defined(PAIRWISE_SLOPE_LIMITER_GIZMO_CODE)

#if !defined(DONT_BIN_MFM_FLUXES) && defined(_OPENMP)
    if (!(MfmNgbLockList = (omp_lock_t *)mymalloc("MfmNgbLockList", bytes = All.MaxPartSph * sizeof(omp_lock_t))))
    {
        ENDRUN_ANY("failed to allocate memory for %d mfm neighbor flux locks (%g MB).\n", All.MaxPartSph,
                   bytes / (1024.0 * 1024.0));
    }
    bytes_tot += bytes;

    for (int i = 0; i < All.MaxPartSph; i++)
    { // note loop gets worse if parallelised
        omp_init_lock(&MfmNgbLockList[i]);
    }
#endif // !defined(DONT_BIN_MFM_FLUXES) && defined(_OPENMP)
#endif // GADGET_HYDRO == HYDRO_MFM

#ifdef AR_TREEBUILD_PARALLEL
    TIMER_PUSH(7, "initialising_openmp_locks");
    double tree_alloc_factor = DMAX(All.TreeAllocFactor, 1.);
    int _MaxNodes = (int)(All.MaxPart * tree_alloc_factor) + MaxTopNodes;
    if (!(NodesLockList = (omp_lock_t *)mymalloc("NodesLockList", bytes = (_MaxNodes + 1) * sizeof(omp_lock_t))))
    {
        ENDRUN_ANY("failed to allocate memory for %d tree-nodes locks (%g MB).\n", _MaxNodes,
                   bytes / (1024.0 * 1024.0));
    }
    bytes_tot += bytes;

    for (int i = 0; i < _MaxNodes + 1; i++)
    { // note loop gets worse if parallelised
        omp_init_lock(&NodesLockList[i]);
    }

    VERBOSE(3, "Allocated %d locks: my TreeAllocFactor=%g; All.MaxPart=%d; NTopnodes=%d", _MaxNodes + 1,
            tree_alloc_factor, All.MaxPart, NTopnodes);
    NumberOfAllocatedNodeLocks = _MaxNodes;

    TIMER_POP(7, "initialising_openmp_locks");
#endif // AR_TREEBUILD_PARALLEL

#ifdef PXP_OPENMP
    if (!(pxpPartLockList = (omp_lock_t *)mymalloc("pxpPartLockList", bytes = All.MaxPart * sizeof(omp_lock_t))))
    {
        ENDRUN("failed to allocate memory for %d PXP particle locks (%g MB).\n", All.MaxPart,
               bytes / (1024.0 * 1024.0));
    }
    bytes_tot += bytes;

    for (int i = 0; i < All.MaxPart; ++i)
    { // note loop gets worse if parallelised
        omp_init_lock(&pxpPartLockList[i]);
    }
#endif // PXP_OPENMP

#ifdef DK_SPECTRAL_SN_SEEDING
#ifdef LMB_CR_PROTONS
    CR_SNIa_pE = (float *)mymalloc("CR_SNIa_pE", sizeof(float) * LMB_CR_PROTONS);
    CR_SNIa_pN = (float *)mymalloc("CR_SNIa_pN", sizeof(float) * LMB_CR_PROTONS);
    CR_SNII_pE = (float *)mymalloc("CR_SNII_pE", sizeof(float) * LMB_CR_PROTONS);
    CR_SNII_pN = (float *)mymalloc("CR_SNII_pN", sizeof(float) * LMB_CR_PROTONS);
    CR_SNIIstar_pE = (float *)mymalloc("CR_SNIIstar_pE", sizeof(float) * LMB_CR_PROTONS);
    CR_SNIIstar_pN = (float *)mymalloc("CR_SNIIstar_pN", sizeof(float) * LMB_CR_PROTONS);
#endif //  LMB_CR_PROTONS

#ifdef LMB_CR_ELECTRONS
    CR_SNIa_eE = (float *)mymalloc("CR_SNIa_eE", sizeof(float) * LMB_CR_ELECTRONS);
    CR_SNIa_eN = (float *)mymalloc("CR_SNIa_eN", sizeof(float) * LMB_CR_ELECTRONS);
    CR_SNII_eE = (float *)mymalloc("CR_SNII_eE", sizeof(float) * LMB_CR_ELECTRONS);
    CR_SNII_eN = (float *)mymalloc("CR_SNII_eN", sizeof(float) * LMB_CR_ELECTRONS);
    CR_SNIIstar_eE = (float *)mymalloc("CR_SNIIstar_eE", sizeof(float) * LMB_CR_ELECTRONS);
    CR_SNIIstar_eN = (float *)mymalloc("CR_SNIIstar_eN", sizeof(float) * LMB_CR_ELECTRONS);
#endif // LMB_CR_ELECTRONS
#endif // DK_SPECTRAL_SN_SEEDING
}

#ifdef ACC_OPENMP
void allocateAPL()
{

    size_t bytes;

    if (APLNumPartOld < All.MaxPart)
    {
        // This is for only the first time we enter into this routine, for subsequent calls the variable will be true.
        if (APLNumPartOld)
        {
            VERBOSE(3, "Free ActiveParticleList in beginning of timestep %d %d", All.MaxPart, GpuAPLAlloc);

            // Nitya - I am having to do this roundabout since the routine is being called multiple times in diff places
            // and the GPU pointer is being deleted twice
            // before its mapped to the host pointer in OpenACC/gpu

            if (GpuAPLAlloc)
            {
                update_openacc_APL_exit(); // delete in GPU
            }

#if defined(ACC_HOST)
            omp_target_free(ActiveParticleList, omp_get_default_device());
            ActiveParticleList = NULL;
#else
            myfree(ActiveParticleList); // delete on CPU
#endif
        }

#if defined(ACC_HOST) // Nitya alloc on the host
        ActiveParticleList = (int *)omp_target_alloc_host(All.MaxPart * sizeof(int), omp_get_default_device());
#else
        ActiveParticleList = (int *)mymalloc("ActiveParticleList", bytes = All.MaxPart * sizeof(int));
#endif

        GpuAPLAlloc = 1;
        APLNumPartOld = All.MaxPart;

        VERBOSE(3, "Alloced ActiveParticleList %d %d %d", APLNumPartOld, All.MaxPart, GpuAPLAlloc);
    }
}
#endif
