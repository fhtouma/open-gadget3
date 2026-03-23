/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief This file contains functions for the for smoothed values in the hydrodynamics.
 *
 * @author OpenGadget3-development team, led by Volker Springel and Klaus Dolag.
 *
 * @copyright Copyright (c) 2024, Volker Springel, Klaus Dolag, and all contributing authors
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
 * Changes by NVIDIA Corp. (see change logs) are licensed as follows:
 *
 * Permission is hereby granted, free of charge, to any person obtaining a
 * copy of this software and associated documentation files (the "Software"),
 * to deal in the Software without restriction, including without limitation
 * the rights to use, copy, modify, merge, publish, distribute, sublicense,
 * and/or sell copies of the Software, and to permit persons to whom the
 * Software is furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gsl/gsl_math.h>

#include "../CodeBase/allvars.hpp"
#include "../CodeBase/proto.hpp"
#include "../System/communication.hpp"
#include "kernel.hpp"

#define LOCK_NEXPORT
#define UNLOCK_NEXPORT

#if (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM)) || defined(LT_SMOOTH_Z) ||                           \
    defined(LT_SMOOTH_XCLD) || defined(LT_TRACK_WINDS) || defined(GM_DMVELS)

int smooth_isactive(int);
#ifdef LT_STELLAREVOLUTION
#if defined(LT_USE_DENSITY_IN_WEIGHT) && !defined(LT_USE_KERNEL_IN_WEIGHT)
#error "the option of weighting by mass/density is not yet implemented"
#endif // defined( LT_USE_DENSITY_IN_WEIGHT ) && !defined( LT_USE_KERNEL_IN_WEIGHT )
#endif // LT_STELLAREVOLUTION

/**
 * @brief Structure for communication during the density computation. Holds data that is sent to other processors.
 */
static struct smoothdata_in
{
    MyLongDouble Pos[3];
    MyFloat Hsml;
    int NodeList[NODELISTLENGTH];
#ifdef WINDS
    MyFloat DelayTime; // Gian Luigi 280723
#endif // WINDS
} *SmoothDataIn, *SmoothDataGet;

/**
 * @brief Structure for communication during the density computation. Holds data that is recieved from other processors.
 */
static struct smoothdata_out
{
#ifdef SMOOTH_PHI
    MyFloat SmoothPhi;
#endif // SMOOTH_PHI
#if (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))
    MyFloat SmoothDivB;
#endif // (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))
#ifdef BLACK_HOLES
    MyLongDouble SmoothedEntr;
#endif // BLACK_HOLES

#if defined(LT_STELLAREVOLUTION) || !defined(LT_USE_DENSITY_IN_WEIGHT)
    // this is intended to be temporary, only until the neighbours issue
    // in not clarified
    MyFloat StellarWeight;
#endif // defined(LT_STELLAREVOLUTION) || !defined(LT_USE_DENSITY_IN_WEIGHT)

#ifdef LT_SMOOTH_Z
#ifdef LT_SMOOTH_ALLMETALS
    MyFloat Zsmooth[LT_NMetP];
#else // LT_SMOOTH_ALLMETALS
    float Zsmooth;
#endif // LT_SMOOTH_ALLMETALS
#ifdef LT_SMOOTH_SIZE
    float SmoothDens;
#endif // LT_SMOOTH_SIZE
#endif // LT_SMOOTH_Z
#ifdef LT_SMOOTH_XCLD
    float XCLDsmooth;
#endif // LT_SMOOTH_XCLD
#ifdef LT_TRACK_WINDS
    float AvgHsml;
#endif // LT_TRACK_WINDS
#ifdef GM_DMVELS
    MyAtLeastDouble DmAveVel2, DmAveVel;
    int Ndm;
#endif // GM_DMVELS
    MyFloat DensityNorm;
} *SmoothDataResult, *SmoothDataOut;

/**
 * @brief Compute smoothed values for various quantities in the SPH scheme.
 *
 * This function computes smoothed values for various quantities in the SPH scheme, such as interpolants,
 * density-related factors, metallicity, cloud fraction, and average smoothing length. It involves exchanging particle
 * data between tasks, evaluating the smoothed quantities for local and imported particles, and updating the particle
 * properties accordingly.
 */
void smoothed_values(void)
{
    int ndone, ndone_flag;

    /* Display information message that this step is executed on Task 0 ... */
    VERBOSE(2, "Updating SPH interpolants for:"
#ifdef SMOOTH_PHI
               " (Phi - Dedner)"
#endif // SMOOTH_PHI
#if (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))
               " (DivB) "
#endif // (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))
#if defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
               " (rho around stars)"
#endif // defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
#ifdef LT_SMOOTH_Z
               " (metallicity)"
#endif // LT_SMOOTH_Z
#ifdef LT_SMOOTH_XCLD
               " (cloud fraction)"
#endif // LT_SMOOTH_XCLD
#ifdef LT_TRACK_WINDS
               " (Hsml)"
#endif // LT_TRACK_WINDS
               "\n");

    int NTaskTimesNumPart;

    NTaskTimesNumPart = ((int)(maxThreads)) * ((int)(NumPart / DENSITY_LESS_NGB_FACTOR));

    Ngblist = (int *)mymalloc("Ngblist", NTaskTimesNumPart * sizeof(int));

    All.BunchSize =
        (int)((All.BufferSize * 1024 * 1024) /
              (sizeof(struct data_index) + sizeof(struct data_nodelist) + sizeof(struct smoothdata_in) +
               sizeof(struct smoothdata_out) + sizemax(sizeof(struct smoothdata_in), sizeof(struct smoothdata_out))));

    DataIndexTable = (struct data_index *)mymalloc("DataIndexTable", All.BunchSize * sizeof(struct data_index));
    DataNodeList = (struct data_nodelist *)mymalloc("DataNodeList", All.BunchSize * sizeof(struct data_nodelist));

#if defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
    unsigned int appended, tot_appended, alreadyactive, tot_alreadyactive;

    appended = append_chemicallyactive_particles(&alreadyactive);
    MPI_Allreduce(&appended, &tot_appended, 1, MPI_UNSIGNED, MPI_SUM, MYMPI_COMM_WORLD);
    MPI_Allreduce(&alreadyactive, &tot_alreadyactive, 1, MPI_UNSIGNED, MPI_SUM, MYMPI_COMM_WORLD);
    if (ThisTask == 0 && (tot_appended > 0 || tot_alreadyactive > 0))
    {
        VERBOSE(2, "%u chemically active particles queued for smoothing calculation (%u already active)..\n",
                tot_appended, tot_alreadyactive);
    }
#endif // defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)

    NextParticle = FirstActiveParticle; /* begin with this index */

    do
    {
        BufferFullFlag = 0;
        Nexport = 0;
        int save_NextParticle = NextParticle;

        TIMER_PUSH(1, "SMTHCOMPUTE");

#ifdef _OPENMP
#pragma omp parallel
#endif // _OPENMP
        {
            int mainthreadid = ThisThread;
            smoothed_evaluate_primary(&mainthreadid); /* do local particles and prepare export list */
        }
        TIMER_POP(1, "SMTHCOMPUTE");

        prepare_sendrec_offset_send(save_NextParticle, 1);

        SmoothDataGet = (struct smoothdata_in *)mymalloc("SmoothDataGet", Nimport * sizeof(struct smoothdata_in));
        SmoothDataIn = (struct smoothdata_in *)mymalloc("SmoothDataIn", Nexport * sizeof(struct smoothdata_in));

        /* prepare particle data for export */
        for (int j = 0; j < Nexport; j++)
        {
            int place = DataIndexTable[j].Index;

            SmoothDataIn[j].Pos[0] = P[place].Pos[0];
            SmoothDataIn[j].Pos[1] = P[place].Pos[1];
            SmoothDataIn[j].Pos[2] = P[place].Pos[2];
            SmoothDataIn[j].Hsml = P[place].Hsml;
#ifdef LT_SMOOTH_SIZE
            if ((SmoothDataIn[j].SmoothHsml = SmoothDataIn[j].Hsml * All.SmoothRegionSize) > All.SmoothRegionSizeMax)
                SmoothDataIn[j].SmoothHsml = All.SmoothRegionSizeMax;
#endif // LT_SMOOTH_SIZE
            memcpy(SmoothDataIn[j].NodeList, DataNodeList[DataIndexTable[j].IndexGet].NodeList,
                   NODELISTLENGTH * sizeof(int));
        }

        /* exchange particle data */
        TIMER_PUSH(1, "SMTH_COMM");
        templated_exchange_data_Sendrecv(SmoothDataIn, SmoothDataGet, TAG_SMOOTH_A, Send_offset, Send_count,
                                         Recv_offset, Recv_count);
        TIMER_POP(1, "SMTH_COMM");

        myfree(SmoothDataIn);
        SmoothDataResult =
            (struct smoothdata_out *)mymalloc("SmoothDataResult", Nimport * sizeof(struct smoothdata_out));
        SmoothDataOut = (struct smoothdata_out *)mymalloc("SmoothDataOut", Nexport * sizeof(struct smoothdata_out));

        /* now do the particles that were sent to us */
        TIMER_PUSH(1, "SMTHCOMPUTE");
        NextJ = 0;

#ifdef _OPENMP
#pragma omp parallel
#endif // _OPENMP
        {
            int mainthreadid = ThisThread;
            smoothed_evaluate_secondary(&mainthreadid);
        }
        TIMER_POP(1, "SMTHCOMPUTE");

        if (NextParticle < 0)
        {
            ndone_flag = 1;
        }
        else
        {
            ndone_flag = 0;
        }

        TIMER_PUSH(1, "SMTHWAIT");
        MPI_Allreduce(&ndone_flag, &ndone, 1, MPI_INT, MPI_SUM, MYMPI_COMM_WORLD);
        TIMER_POPPUSH(1, "SMTHWAIT", "SMTH_COMM");
        templated_exchange_data_Sendrecv(SmoothDataResult, SmoothDataOut, TAG_SMOOTH_B, Recv_offset, Recv_count,
                                         Send_offset, Send_count);
        TIMER_POPPUSH(1, "SMTH_COMM", "SMTHCOMPUTE");

        /* add the result to the local particles */
        for (int j = 0; j < Nexport; j++)
        {
            int place = DataIndexTable[j].Index;

            if (P[place].Type == 0)
            {
#ifdef GM_DMVELS
                SphP[place].DmAveVel += SmoothDataOut[j].DmAveVel;
                SphP[place].DmAveVel2 += SmoothDataOut[j].DmAveVel2;
                SphP[place].Ndm += SmoothDataOut[j].Ndm;
#endif

#ifdef SMOOTH_PHI
                SphP[place].SmoothPhi += SmoothDataOut[j].SmoothPhi;
#endif // SMOOTH_PHI
#if (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))
                SphP[place].SmoothDivB += SmoothDataOut[j].SmoothDivB;
#endif // (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))

#ifdef LT_SMOOTH_Z
#ifdef LT_SMOOTH_ALLMETALS
                for (int sp = 0; sp < LT_NMetP; sp++)
                    SphP[place].Zsmooth[sp] += SmoothDataOut[j].Zsmooth[sp];
#else // LT_SMOOTH_ALLMETALS
                SphP[place].Zsmooth += SmoothDataOut[j].Zsmooth;
#endif // LT_SMOOTH_ALLMETALS
#ifdef LT_SMOOTH_SIZE
                SphP[place].SmoothDens += SmoothDataOut[j].SmoothDens;
                SphP[place].SmoothNgb += SmoothDataOut[j].SmoothNgb;
#endif // LT_SMOOTH_SIZE
#endif // LT_SMOOTH_Z

#ifdef LT_SMOOTH_CLDX
                SphP[place].XCLDsmooth += SmoothDataOut[j].XCLDsmooth;
#endif // LT_SMOOTH_CLDX
#ifdef LT_TRACK_WINDS
                SphP[place].AvgHsml += SmoothDataOut[j].AvgHsml;
#endif // LT_TRACK_WINDS

                SphP[place].DensityNorm += SmoothDataOut[j].DensityNorm;
            }

#if defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
            if (P[place].Type == 4)
            {
                MetP[P[place].pt.MetID].weight += SmoothDataOut[j].DensityNorm;
            }
#endif // defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
        }
        TIMER_POP(1, "SMTHCOMPUTE");

        myfree(SmoothDataOut);
        myfree(SmoothDataResult);
        myfree(SmoothDataGet);
    } while (ndone < NTask);

    myfree(DataNodeList);
    myfree(DataIndexTable);
    myfree(Ngblist);

    /* do final operations on results */
    TIMER_PUSH(1, "SMTHCOMPUTE");
    for (int i = FirstActiveParticle; i >= 0; i = NextActiveParticle[i])
    {
        if (smooth_isactive(i))
        {
            if (P[i].Type == 0)
            {
#ifdef GM_DMVELS
                if (SphP[i].Ndm > 0)
                {
                    SphP[i].DmAveVel /= SphP[i].Ndm;
                    SphP[i].DmAveVel2 /= SphP[i].Ndm;
                }
#endif

#ifdef SMOOTH_PHI
                SphP[i].SmoothPhi /= SphP[i].DensityNorm;
#endif // SMOOTH_PHI
#if (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))
                SphP[i].SmoothDivB /= SphP[i].DensityNorm;
#endif // (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))

#ifdef LT_SMOOTH_Z
                {
#ifdef LT_SMOOTH_SIZE
                    double DensityFactor = SphP[i].SmoothDens;
#else // LT_SMOOTH_SIZE
                    double DensityFactor = SphP[i].DensityNorm;
#endif // LT_SMOOTH_SIZE
#ifdef LT_SMOOTH_ALLMETALS
                    for (int sp = 0; sp < LT_NMetP; sp++)
                    {
                        SphP[i].Zsmooth[sp] /= DensityFactor;
                    }
#else // LT_SMOOTH_ALLMETALS
                    SphP[i].Zsmooth /= DensityFactor;
#endif // LT_SMOOTH_ALLMETALS
                }

#endif // LT_SMOOTH:Z
#ifdef LT_SMOOTH_XCLD
                SphP[i].XCLDsmooth /= SphP[i].DensityNorm;
#endif // LT_SMOOTH_XCLD
#ifdef LT_TRACK_WINDS
                SphP[i].AvgHsml /= SphP[i].DensityNorm;
#endif // LT_TRACK_WINDS
#ifdef LT_SMOOTH_SIZE
                AvgSmoothN++;
                double SmoothSize;
                if ((SmoothSize = P[i].Hsml * All.SmoothRegionSize) > All.SmoothRegionSizeMax)
                {
                    SmoothSize = All.SmoothRegionSizeMax;
                }
                AvgSmoothSize += SmoothSize;
                if (SmoothSize < MinSmoothSize)
                {
                    MinSmoothSize = SmoothSize;
                }
                if (SmoothSize > MaxSmoothSize)
                {
                    MaxSmoothSize = SmoothSize;
                }

                AvgSmoothNgb += SphP[i].SmoothNgb;
                if (SphP[i].SmoothNgb < MinSmoothNgb)
                {
                    MinSmoothNgb = SphP[i].SmoothNgb;
                }
                if (SphP[i].SmoothNgb > MaxSmoothNgb)
                {
                    MaxSmoothNgb = SphP[i].SmoothNgb;
                }
#endif // LT_SMOOTH_SIZE
            }
        }
    }
    TIMER_POP(1, "SMTHCOMPUTE");

#if defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
    if (tot_alreadyactive + tot_appended > 0)
    {
        drop_chemicallyactive_particles();
    }
#endif // defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
}

/**
 * @brief Evaluate smoothed quantities for a target particle.
 *
 * This function computes smoothed quantities for a target particle in the SPH scheme.
 * It iterates over neighboring particles within the smoothing length and computes various smoothed quantities such as
 * density, velocity, metallicity, etc. The computed values are stored in the target particle's properties or in a
 * result structure depending on the evaluation mode. This function represents the core of the SPH density computation.
 * The target particle may either be local, or reside in the communication buffer.
 *
 * @param target The index of the target particle for which smoothed quantities are being evaluated.
 * @param mode The evaluation mode indicating whether the function is being called for local particles or imported
 * particles.
 * @param exportflag A pointer to an array indicating whether a particle needs to be exported to another process.
 * @param exportnodecount A pointer to an array indicating the number of particles to be exported to each node.
 * @param exportindex A pointer to an array storing the indices of particles to be exported.
 * @param ngblist An array storing the indices of neighboring particles within the smoothing length.
 * @return An integer indicating success (0) or failure (-1) of the evaluation process.
 */
int smoothed_evaluate(int target, int mode, int *exportflag, int *exportnodecount, int *exportindex, int *ngblist)
{
    int startnode;
    double h, h2, hinv, hinv3, hinv4;
    double wk, dwk;
    MyLongDouble *pos;
    double DensityNorm = 0;

    struct kernel_density kernel;

#ifdef GM_DMVELS
    double DmAveVel2, DmAveVel;
    int Ndm;
#endif

#ifdef SMOOTH_PHI
    double SmoothPhi = 0.0;
#endif // SMOOTH_PHI
#if (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))
    double SmoothDivB = 0.0;
#endif // (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))

#ifdef GM_DMVELS
    DmAveVel2 = DmAveVel = 0.;
    Ndm = 0;
#endif // GM_DMVELS

#ifdef LT_SMOOTH_Z

#ifdef LT_SMOOTH_ALLMETALS
    MyDouble Zrho[LT_NMetP] = {0};
#else // LT_SMOOTH_ALLMETALS
    MyDouble getmetallicity;
    MyDouble Zrho = 0;
#endif // LT_SMOOTH_ALLMETALS

#ifdef LT_SMOOTH_SIZE
    int SmoothNgb = 0;
    double su;
    DOUBLE SmoothDens = 0;
    DOUBLE SmoothHsml = 0;
#endif // LT_SMOOTH_SIZE

#endif // LT_SMOOTH_Z

#ifdef LT_SMOOTH_XCLD
    DOUBLE XCLDsmooth = 0;
#endif // LT_SMOOTH_XCLD

#ifdef WINDS
    MyFloat DelayTime;
#endif // WINDS

#ifdef LT_TRACK_WINDS
    DOUBLE AvgHsml = 0;
#endif // LT_TRACK_WINDS

    if (mode == 0)
    {
        pos = P[target].Pos;
        h = P[target].Hsml;
#ifdef WINDS
        DelayTime = (P[target].Type == 0 ? SphP[target].DelayTime : 0);
#endif // WINDS
#if defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
        if (P[target].Type == 4)
        {
            MetP[P[target].pt.MetID].weight = 0;
        }
#endif // defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
    }
    else
    {
        pos = SmoothDataGet[target].Pos;
        h = SmoothDataGet[target].Hsml;
#ifdef WINDS
        DelayTime = SmoothDataGet[target].DelayTime;
#endif // WINDS
    }

    h2 = h * h;

    kernel_hinv(h, &kernel.hinv, &kernel.hinv3, &kernel.hinv4);

#if defined(LT_SMOOTH_Z) && defined(LT_SMOOTH_ALLMETALS)
    memset(Zrho, 0, LT_NMetP * sizeof(MyDouble));
#endif // defined(LT_SMOOTH_Z) && defined(LT_SMOOTH_ALLMETALS)

#ifdef LT_SMOOTH_SIZE
    if ((SmoothHsml = h * All.SmoothRegionSize) > All.SmoothRegionSizeMax)
    {
        SmoothHsml = All.SmoothRegionSizeMax;
    }
    kernel_hinv(SmoothHsml, &shinv, &shinv3, &shinv4);
    SmoothNgb = 0;
#endif // LT_SMOOTH_SIZE

    if (mode == 0)
    {
        startnode = All.MaxPart; /* root node */
    }
    else
    {
        startnode = SmoothDataGet[target].NodeList[0];
        startnode = Nodes[startnode].u.d.nextnode; /* open it */
    }

    int listindex = 0;
    while (startnode >= 0)
    {
        while (startnode >= 0)
        {
#ifndef GM_DMVELS
            int numngb_inbox = ngb_treefind_variable_threads(&pos[0], h, target, &startnode, mode, exportflag,
                                                             exportnodecount, exportindex, ngblist);
#else // GM_DMVELS
            int numngb_inbox = ngb_treefind_variable_threads_dmvelfb(&pos[0], h, target, &startnode, mode, exportflag,
                                                                     exportnodecount, exportindex, ngblist);
#endif // GM_DMVELS

            ENDRUN_IF(numngb_inbox > NumPart / DENSITY_LESS_NGB_FACTOR,
                      "smooth simple: Number of neighbours found (%d) exceeds allowed number (%d) derived from "
                      "NumPart/DENSITY_LESS_NGB_FACTOR, to continue, increase DENSITY_LESS_NGB_FACTOR (currently %f, "
                      "max possible val would be 1) !!\n",
                      numngb_inbox, (int)(NumPart / DENSITY_LESS_NGB_FACTOR), (double)DENSITY_LESS_NGB_FACTOR);

            if (numngb_inbox < 0)
            {
                return -1;
            }

            for (int n = 0; n < numngb_inbox; n++)
            {
                int j = ngblist[n];

#ifdef BLACK_HOLES
                if (P[j].Mass == 0)
                {
                    continue;
                }
#endif // BLACK_HOLES

#ifdef GM_DMVELS
                if (P[j].Type == 1)
                {
                    double v2;
                    v2 = P[j].Vel[0] * P[j].Vel[0] + P[j].Vel[1] * P[j].Vel[1] + P[j].Vel[2] * P[j].Vel[2];

                    Ndm++;
                    DmAveVel2 += v2;
                    DmAveVel += sqrt(v2);
                    continue; /* nothing else to be done with a DM neigh */
                }
#endif // GM_DMVELS

#ifdef WINDS
                if (SphP[j].DelayTime > 0) /* partner is a wind particle */
#if defined(LT_STELLAREVOLUTION) || defined(BLACK_HOLES)
                    // 	  if(DelayTime > 0 || local.Type == 5)	/* WIND/WIND or BH/WIND -> ignored for density */
                    //  Gian Luigi 280723 condition above seems to me brutally copied from density.c "local" not defined
                    //  here

                    if (DelayTime > 0) /* WIND/WIND or BH/WIND -> ignored for density */

#else // defined(LT_STELLAREVOLUTION) || defined(BLACK_HOLES)
                    if (DelayTime > 0) /* WIND/WIND -> ignored for density */
#endif // defined(LT_STELLAREVOLUTION) || defined(BLACK_HOLES)
                        continue;
#endif // WINDS

                kernel.dx = pos[0] - P[j].Pos[0];
                kernel.dy = pos[1] - P[j].Pos[1];
                kernel.dz = pos[2] - P[j].Pos[2];

#ifdef PERIODIC /*  now find the closest image in the given box size  */
                kernel.dx = NEAREST_X(kernel.dx);
                kernel.dy = NEAREST_Y(kernel.dy);
                kernel.dz = NEAREST_Z(kernel.dz);
#endif // PERIODIC
                double r2 = kernel.dx * kernel.dx + kernel.dy * kernel.dy + kernel.dz * kernel.dz;

                if (r2 < h2)
                {
                    double mass_j;
                    kernel.r = sqrt(r2);

                    double u = kernel.r * kernel.hinv;
                    kernel_main(u, kernel.hinv3, kernel.hinv4, &kernel.wk, &kernel.dwk, 0);
#ifdef GM_MUPPI
                    if (SphP[j].MultiPhase > 0)
                    {
                        mass_j = (P[j].Mass - SphP[j].M_sf);
                    }
                    else
                    {
                        mass_j = P[j].Mass;
                    }
#else // GM_MUPPI
                    mass_j = P[j].Mass;
#endif // GM_MUPPI

                    kernel.wk /= SphP[j].Density;

#ifdef SMOOTH_PHI
                    SmoothPhi += mass_j * kernel.wk * SphP[j].PhiPred;
#endif // SMOOTH_PHI
#if (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))
                    SmoothDivB += mass_j * kernel.wk * SphP[j].divB;
#endif // (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))

#ifdef LT_SMOOTH_Z

#ifndef LT_SMOOTH_SIZE
                    double swk;
                    if (r <= SmoothHsml)
                    {
                        SmoothNgb++;

                        double sdwk;
                        double su = r * shinv;
                        kernel_main(su, shinv3, shinv4, &swk, &sdwk, 0);

                        swk /= SphP[j].Density;
#else // LT_SMOOTH_SIZE
#define swk wk
#endif // LT_SMOOTH_SIZE

#ifdef LT_SMOOTH_ALLMETALS
                        for (int sp = 0; sp < LT_NMetP; sp++)
                        {
                            Zrho[sp] += (MyDouble)SphP[j].Metals[sp] * swk;
                        }
#else // LT_SMOOTH_ALLMETALS

                    double getmetallicity = get_metallicity(j, -1);
                    Zrho += (MyDouble)getmetallicity * mass_j * swk;
#endif // LT_SMOOTH_ALLMETALS
#ifdef LT_SMOOTH_SIZE
                    }
#else // LT_SMOOTH_SIZE
#undef swk
#endif // LT_SMOOTH_SIZE
#endif // LT_SMOOTH_Z

#ifdef LT_SMOOTH_XCLD
                    XCLDsmooth += (MyDouble)SphP[j].x * mass_j * kernel.wk;
#endif // LT_SMOOTH_XCLD

#ifdef LT_TRACK_WINDS
                    AvgHsml += (MyDouble)SphP[j].Hsml * mass_j * kernel.wk;
#endif // LT_TRACK_WINDS

                    DensityNorm += mass_j * kernel.wk;
                }
            }
        }
        if (mode == 1)
        {
            listindex++;
            if (listindex < NODELISTLENGTH)
            {
                startnode = SmoothDataGet[target].NodeList[listindex];
                if (startnode >= 0)
                {
                    startnode = Nodes[startnode].u.d.nextnode; /* open it */
                }
            }
        }
    }

    if (mode == 0)
    {
#if defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
        if (Type == 4)
        {
            MetP[P[target].pt.MetID].weight = DensityNorm;
        }

        if (P[target].Type == 0) /* protect to write into SphP with target not to be a gas particle ! */
        {
#endif

#ifdef GM_DMVELS
            SphP[target].DmAveVel2 = DmAveVel2;
            SphP[target].DmAveVel = DmAveVel;
            SphP[target].Ndm = Ndm;
#endif

#ifdef SMOOTH_PHI
            SphP[target].SmoothPhi = SmoothPhi;
#endif // SMOOTH_PHI
#if (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))
            SphP[target].SmoothDivB = SmoothDivB;
#endif // (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))

#ifdef LT_SMOOTH_Z
#ifdef LT_SMOOTH_ALLMETALS
            for (int sp = 0; sp < LT_NMetP; sp++)
            {
                SphP[target].Zsmooth[sp] = (float)Zrho[sp];
            }
#else // LT_SMOOTH_ALLMETALS
            SphP[target].Zsmooth = (float)Zrho;
#endif // LT_SMOOTH_ALLMETALS
#ifdef LT_SMOOTH_SIZE
            SphP[target].SmoothDens = (float)SmoothDens;
            SphP[target].SmoothNgb = SmoothNgb;
#endif // LT_SMOOTH_SIZE
#endif // LT_SMOOTH_Z

#ifdef LT_SMOOTH_XCLD
            SphP[target].XCLDsmooth = (float)XCLDsmooth;
#endif // LT_SMOOTH_XCLD

#ifdef LT_TRACK_WINDS
            SphP[target].AvgHsml = (float)AvgHsml;
#endif // LT_TRACK_WINDS

            SphP[target].DensityNorm = DensityNorm;

#if defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
        }
#endif // defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
    }
    else
    {

#ifdef GM_DMVELS
        SmoothDataResult[target].DmAveVel2 = DmAveVel2;
        SmoothDataResult[target].DmAveVel = DmAveVel;
        SmoothDataResult[target].Ndm = Ndm;
#endif

#ifdef SMOOTH_PHI
        SmoothDataResult[target].SmoothPhi = SmoothPhi;
#endif // SMOOTH_PHI
#if (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))
        SmoothDataResult[target].SmoothDivB = SmoothDivB;
#endif // (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))

#ifdef LT_SMOOTH_Z
#ifdef LT_SMOOTH_ALLMETALS
        for (int sp = 0; sp < LT_NMet; sp++)
        {
            SmoothDataResult[target].Zsmooth[sp] = (float)Zrho[sp];
        }
#else // LT_SMOOTH_ALLMETALS
        SmoothDataResult[target].Zsmooth = (float)Zrho;
#endif // LT_SMOOTH_ALLMETALS
#ifdef LT_SMOOTH_SIZE
        SmoothDataResult[target].SmoothDens = (float)SmoothDens;
        SmoothDataResult[target].SmoothNgb = SmoothNgb;
#endif // LT_SMOOTH_SIZE
#endif // LT_SMOOTH_Z

#ifdef LT_SMOOTH_XCLD
        SmoothDataResult[target].XCLDsmooth = (float)XCLDsmooth;
#endif // LT_SMOOTH_XCLD

#ifdef LT_TRACK_WINDS
        SmoothDataResult[target].AvgHsml = (float)AvgHsml;
#endif // LT_TRACK_WINDS

        SmoothDataResult[target].DensityNorm = DensityNorm;
    }

    return 0;
}

/**
 * @brief Primary function for parallel evaluation of smoothed quantities.
 *
 * This function is the primary function for parallel evaluation of smoothed quantities for particles.
 * It is intended to be executed by multiple threads concurrently. Each thread is responsible for evaluating smoothed
 * quantities for a subset of particles in the simulation. The function iterates over particles, checks if they are
 * active, and if so, calls the `smoothed_evaluate` function to compute smoothed quantities for the particle.
 *
 * @param p A pointer to an integer representing the thread ID.
 * @return A null pointer indicating successful execution of the function.
 */
void *smoothed_evaluate_primary(void *p)
{
    int thread_id = *(int *)p;
    int *exportflag, *exportnodecount, *exportindex, *ngblist;

    ngblist = Ngblist + thread_id * ((int)(NumPart / DENSITY_LESS_NGB_FACTOR));

    exportflag = Exportflag + thread_id * NTask;
    exportnodecount = Exportnodecount + thread_id * NTask;
    exportindex = Exportindex + thread_id * NTask;

    /* Note: exportflag is local to each thread */
    for (int j = 0; j < NTask; j++)
    {
        exportflag[j] = -1;
    }

    while (1)
    {
        int i;
        int exitFlag = 0;
        LOCK_NEXPORT;
#ifdef _OPENMP
#pragma omp critical(_nexport_1_smth_)
#endif // _OPENMP
        {
            if (BufferFullFlag != 0 || NextParticle < 0)
            {
                exitFlag = 1;
            }
            else
            {
#ifdef _OPENMP
                do
                {
                    i = NextParticle;
                    NextParticle = NextActiveParticle[NextParticle];
                    if (NextParticle < 0)
                    {
                        break;
                    }
                    ProcessedFlag[i] = 1;
                } while (!smooth_isactive(i));
                ProcessedFlag[i] = 0;
#else // _OPENMP
                i = NextParticle; // GLG & CR 010823 "i"i was rideclared  here "int i". Wrong because the "i" used to
                                  // call smoothed_evaluate was never incrementeed!
                ProcessedFlag[i] = 0;
                NextParticle = NextActiveParticle[NextParticle];
#endif // _OPENMP
            }
        }
        UNLOCK_NEXPORT;
        if (exitFlag)
        {
            break;
        }

        if (smooth_isactive(i))
        {
            if (smoothed_evaluate(i, 0, exportflag, exportnodecount, exportindex, ngblist) < 0)
            {
                break; /* export buffer has filled up */
            }
        }

        ProcessedFlag[i] = 1; /* particle successfully finished */
    }
    return NULL;
}

/**
 * @brief Secondary function for parallel evaluation of smoothed quantities.
 *
 * This function is a secondary function for parallel evaluation of smoothed quantities for imported particles.
 * It is intended to be executed by multiple threads concurrently. Each thread is responsible for evaluating smoothed
 * quantities for a subset of imported particles in the simulation. The function iterates over imported particle indices
 * and calls the `smoothed_evaluate` function to compute smoothed quantities for each particle.
 *
 * @param p A pointer to an integer representing the thread ID.
 * @return A null pointer indicating successful execution of the function.
 */
void *smoothed_evaluate_secondary(void *p)
{
    int thread_id = *(int *)p;
    int *ngblist;
    int j;

    ngblist = Ngblist + thread_id * ((int)(NumPart / DENSITY_LESS_NGB_FACTOR));

    while (1)
    {
        int dummy;
        LOCK_NEXPORT;
#ifdef _OPENMP
#pragma omp critical(_nexport_2_smth_)
#endif // _OPENMP
        {
            j = NextJ;
            NextJ++;
        }
        UNLOCK_NEXPORT;

        if (j >= Nimport)
        {
            break;
        }

        smoothed_evaluate(j, 1, &dummy, &dummy, &dummy, ngblist);
    }
    return NULL;
}

/**
 * @brief Checks if a particle is active for smoothing calculations.
 *
 * This function checks whether a given particle is active for smoothing calculations based on certain criteria.
 * The criteria include the particle's time bin and type, as well as additional conditions such as stellar evolution,
 * black holes, and chemical activity.
 *
 * @param n The index of the particle to be checked.
 * @return An integer indicating whether the particle is active (1) or inactive (0) for smoothing calculations.
 */
int smooth_isactive(int n)
{
    if (P[n].TimeBin < 0)
    {
        return 0;
    }
#if defined(LT_STELLAREVOLUTION) || defined(BSMOOTH_BND) || defined(GM_DMVELS)
#if (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM)) || defined(LT_SMOOTH_Z) ||                           \
    defined(LT_SMOOTH_XCLD) || defined(LT_TRACK_WINDS) || defined(GM_DMVELS)
    if (P[n].Type == 0)
#ifdef BSMOOTH_BND
        if (P[n].ID == 0)
            if (SphP[n].alfa2 == 0)
#endif // BSMOOTH_BND
#ifdef BLACK_HOLES
                if (P[n].Mass > 0)
#endif // BLACK_HOLES
                    return 1;
#endif // (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM)) || defined(LT_SMOOTH_Z) ||
       // defined(LT_SMOOTH_XCLD) || defined(LT_TRACK_WINDS)

#if defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
    if (P[n].Type == 4)
    {
        return is_chemically_active(i);
    }
#else // defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)
#if !defined GM_DMVELS
#error "we should not be here"
#endif
#endif // defined(LT_STELLAREVOLUTION) && defined(LT_USE_DENSITY_IN_WEIGHT)

    /*
       #ifdef BLACK_HOLES
       if(P[n].Type == 5)
       return 1;
       #endif
     */
    return 0;
#else // defined(LT_STELLAREVOLUTION) || defined(BSMOOTH_BND) || defined(GM_DMVELS)

    int active = IS_SPH_ALIVE(P[n]);
    active += IS_STAR_ACTIVE(P, n);
    active += IS_BLACKHOLE(P[n]);

    return active;
#endif // defined(LT_STELLAREVOLUTION) || defined(BSMOOTH_BND) || defined(GM_DMVELS)
}

#endif // (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM)) ||
       // defined(LT_SMOOTH_Z) || defined(LT_SMOOTH_XCLD) || defined(LT_TRACK_WINDS)
