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
#include <stdarg.h>
#include <string.h>
#include <math.h>
#include <errno.h>
#include <sys/stat.h>
#include <sys/types.h>

#include <iostream>
#include <algorithm>

#ifdef HAVE_HDF5
#include <hdf5.h>
#endif // HAVE_HDF5

#include "../CodeBase/allvars.hpp"
#include "../CodeBase/proto.hpp"

#include "io_matrix.hpp"

#ifdef COOLING
double GetCoolingTimeSTD(double u_old, double rho, double *ne_guess);
#endif // COOLING

#ifdef LT_METAL_COOLING_WAL
#ifdef ACC
#define ACC_IO_C_INCLUDES_LT
#endif // ACC
// #undef ACC
#include "../CoolingSfr/Sfr_LT/lt_wal_cooling.hpp"
#endif // LT_METAL_COOLING_WAL

#ifdef GM_MUPPI
#define SOLAR_MASS_IN_CODE_UNITS (SOLAR_MASS / All.UnitMass_in_g)
#define YEAR_IN_CODE_UNITS (SEC_PER_YEAR / All.UnitTime_in_s)
#endif // GM_MUPPI

static int n_type[6];
static long long ntot_type_all[6];

#ifdef LT_SEvDbg
double metals[2 * LT_NMetP + 3], tot_metals[2 * LT_NMetP + 3];
#endif // LT_SEvDbg

#ifdef LT_SEv_INFO_DETAILS
double DetailsWSum[LT_NMetP], DetailsWoSum[LT_NMetP];
double my_weight_sum_details, My_weight_sum_details;
unsigned int *my_weight_sum_details_N;
#endif // LT_SEv_INFO_DETAILS

#if (defined(LT_STELLAREVOLUTION) || defined(LT_SMOOTH_Z) || defined(LT_METAL_COOLING) || defined(LT_METAL_COOLING_WAL))
#ifdef LT_LOG_SMOOTH
double metalmass;
void Spy_Z(int);
#endif // LT_LOG_SMOOTH
#endif //  (defined(LT_STELLAREVOLUTION) || defined(LT_SMOOTH_Z) || defined(LT_METAL_COOLING) ||
       //  defined(LT_METAL_COOLING_WAL))

#ifdef LT_METAL_COOLING_WAL
double Redshift, DZ;
#endif // LT_METAL_COOLING_WAL

#ifdef WRITE_KEY_FILES
struct key_file_index
{
    peanokey key;
    int filenr;
} *MyKeyData;

struct key_file_list
{
    peanokey low_list, high_list;
    int file_list;
} *KeyFileList, *KeyFileListAll;
#endif // WRITE_KEY_FILES

static int n_info;

/*!
 * @brief Writes a snapshot of the particle distribution to one or several files.
 *
 * This function outputs a snapshot of the particle distribution in Gadget's default
 * file format. Depending on the configuration, the snapshot can be split across
 * multiple files. If `NumFilesPerSnapshot` is greater than 1, the snapshot is divided
 * among several files, with each file containing data from a subset of processors
 * (approximately `NTask/NumFilesPerSnapshot` processors per file).
 *
 * @param num The snapshot file number, which determines the specific file being written.
 * @param flag An integer flag that can influence the file writing process. If `flag` is
 *             `-1`, the function writes the file regardless of the current `DumpFlag`
 *             value. Otherwise, the function only writes the file if `DumpFlag` is `1`
 *             or `2`.
 */
void savepositions(int num, int flag)
{
    char buf[500];
    int filenr, masterTask, lastTask;

#if defined(SFR) || defined(BLACK_HOLES) || defined(FG_MAKE_OUTSIDE_HIGHRES_DM) || defined(FG_MAKE_MAXVEL_DM)
    rearrange_particle_sequence();
#endif // if defined(SFR) || defined(BLACK_HOLES) || defined(FG_MAKE_OUTSIDE_HIGHRES_DM) || defined(FG_MAKE_MAXVEL_DM)

#ifdef PHIDOT
    phidot();
#endif // PHIDOT

#ifdef LMB_CR_OUTPUT_SYNCHROTRON
    synchrotron_emissivity();
#endif // LMB_CR_OUTPUT_SYNCHROTRON

#if defined(JD_DPP) && defined(JD_DPPONSNAPSHOTONLY)
    compute_Dpp(0); /* Particle loop already inside, just add water */
#endif // if defined(JD_DPP) && defined(JD_DPPONSNAPSHOTONLY)

    // Check if it's necessary to write file
    if ((DumpFlag == 1 || DumpFlag == 2) || (flag == -1))
    {
        // Measure CPU time
        TIMER_PUSH(1, "SNAPSHOT");

        VERBOSE(2, "\nwriting snapshot file #%d...  ", num);
#ifdef ORDER_SNAPSHOTS_BY_ID
        double t0, t1;

        if (All.TotN_gas > 0)
        {
            ENDRUN("The option ORDER_SNAPSHOTS_BY_ID does not work yet with gas particles, only simulations with "
                   "collisionless particles are allowed.");
        }

        t0 = second();
        for (int n = 0; n < NumPart; n++)
        {
            P[n].GrNr = ThisTask;
            P[n].SubNr = n;
        }
        parallel_sort(P, NumPart, sizeof(struct particle_data), io_compare_P_ID);
        t1 = second();
        VERBOSE(2, "Reordering of particle-data in ID-sequence took = %g sec ", timediff(t0, t1));
#endif // ORDER_SNAPSHOTS_BY_ID

// Write key files
#ifdef WRITE_KEY_FILES
        for (int n = 0; n < 6; n++)
        {
            NKeys[n] = NKeysTotal[n] = 0;
        }
        domain_Decomposition(0, 1);
#endif // WRITE_KEY_FILES

        CommBuffer = mymalloc("CommBuffer", All.BufferSize * 1024.0 * 1024.0);

        VERBOSE(3, "IO: using %g MB for buffering, %g MB remaining for other buffers ", All.BufferSize,
                FreeBytes / (1024.0 * 1024.0));

        // Check number of processors
        if (NTask < All.NumFilesPerSnapshot)
        {
            ENDRUN("Fatal error.\nNumber of processors must be larger or equal than All.NumFilesPerSnapshot. ");
        }
        // Check snapshot file format
        if (All.SnapFormat < 1 || All.SnapFormat > 3)
        {
            ENDRUN("Unsupported File-Format.");
        }
#ifndef HAVE_HDF5
        if (All.SnapFormat == 3)
        {
            ENDRUN("Code wasn't compiled with HDF5 support enabled! ");
        }
#endif // HAVE_HDF5

        // Determine global and local particle numbers
        for (int n = 0; n < 6; n++)
        {
            n_type[n] = 0;
        }

        for (int n = 0; n < NumPart; n++)
        {
            n_type[P[n].Type]++;
        }

        sumup_large_ints(6, n_type, ntot_type_all);

// Determine global values across all processors
#ifdef WRITE_KEY_FILES
        sumup_large_ints(6, NKeys, NKeysTotal);
#endif // WRITE_KEY_FILES

#ifdef LT_SEvDbg
        for (int i = 0; i < 2 * LT_NMetP + 3; i++)
        {
            metals[i] = tot_metals[i] = 0;
        }
#endif // LT_SEvDbg

#ifdef LT_SEv_INFO_DETAILS
        MPI_Reduce(DetailsW, DetailsWSum, LT_NMetP, MPI_DOUBLE, MPI_SUM, 0, MYMPI_COMM_WORLD);
        MPI_Reduce(DetailsWo, DetailsWoSum, LT_NMetP, MPI_DOUBLE, MPI_SUM, 0, MYMPI_COMM_WORLD);

        if (ThisTask == 0)
        {
            for (int i = 0; i < LT_NMetP; i++)
            {
                VERBOSE(5, "%g DETAILS: %4s :: %12.8g  *  %12.8g ", All.Time, MetNames[i], DetailsWSum[i],
                        DetailsWoSum[i]);
            }
        }
#endif // LT_SEv_INFO_DETAILS

#ifdef LT_METAL_COOLING_WAL
        if (All.ComovingIntegrationOn)
        {
            Redshift = 1.0 / All.Time - 1; /* note that ComovingIntegration is alway on with wal cooling */
        }
        else
        {
            Redshift = 0.0;
        }
        get_cool_redshift(Redshift, &DZ);
#endif // LT_METAL_COOLING_WAL

        /* assign processors to output files */
        distribute_file(All.NumFilesPerSnapshot, 0, 0, NTask - 1, &filenr, &masterTask, &lastTask);

        if (All.NumFilesPerSnapshot > 1)
        {
            if (ThisTask == 0)
            {
#ifdef LONG_OUTPUT_NUMBERS
                sprintf(buf, "%s/snapdir_%04d", All.OutputDir, num);
#else // LONG_OUTPUT_NUMBERS
                sprintf(buf, "%s/snapdir_%03d", All.OutputDir, num);
#endif // LONG_OUTPUT_NUMBERS
                mkdir(buf, 02755);
            }
            MPI_Barrier(MYMPI_COMM_WORLD);
        }

#ifdef LONG_OUTPUT_NUMBERS
        if (All.NumFilesPerSnapshot > 1)
        {
            sprintf(buf, "%s/snapdir_%04d/%s_%04d.%d", All.OutputDir, num, All.SnapshotFileBase, num, filenr);
        }
        else
        {
            sprintf(buf, "%s%s_%04d", All.OutputDir, All.SnapshotFileBase, num);
        }
#else // LONG_OUTPUT_NUMBERS
        if (All.NumFilesPerSnapshot > 1)
        {
            sprintf(buf, "%s/snapdir_%03d/%s_%03d.%d", All.OutputDir, num, All.SnapshotFileBase, num, filenr);
        }
        else
        {
            sprintf(buf, "%s%s_%03d", All.OutputDir, All.SnapshotFileBase, num);
        }
#endif // LONG_OUTPUT_NUMBERS

#if (defined(LT_STELLAREVOLUTION) || defined(LT_SMOOTH_Z) || defined(LT_METAL_COOLING) || defined(LT_METAL_COOLING_WAL))
        XH = HYDROGEN_MASSFRAC;
        yhelium = (1 - XH) / (4 * XH);

#ifdef LT_LOG_SMOOTH
        VERBOSE(5, "logging z-smooth effect.. ");
        Spy_Z(num);
#endif // LT_LOG_SMOOTH
#endif // if (defined(LT_STELLAREVOLUTION) || defined(LT_SMOOTH_Z) || defined(LT_METAL_COOLING) ||
       // defined(LT_METAL_COOLING_WAL))

        int ngroups = All.NumFilesPerSnapshot / All.NumFilesWrittenInParallel;
        if ((All.NumFilesPerSnapshot % All.NumFilesWrittenInParallel))
        {
            ngroups++;
        }

        for (int gr = 0; gr < ngroups; gr++)
        {
            if ((filenr / All.NumFilesWrittenInParallel) == gr) /* ok, it's this processor's turn */
            {
                write_file(buf, masterTask, lastTask);
            }
            MPI_Barrier(MYMPI_COMM_WORLD);
        }

        myfree(CommBuffer);

#ifdef ORDER_SNAPSHOTS_BY_ID
        TIMER_PUSH(2, "restoring_order_of_particle_data");
        parallel_sort(P, NumPart, sizeof(struct particle_data), io_compare_P_GrNr_SubNr);
        TIMER_POP(2, "restoring_order_of_particle_data");
#endif // ORDER_SNAPSHOTS_BY_ID

#ifdef JD_RELAX_CLUSTERS
        VERBOSE(3, "Setting vel=0  ");
        for (size_t ipart = 0; ipart < N_gas; ipart++)
        {
            P[0].Vel[0] = P[0].Vel[1] = P[0].Vel[2] = 0;
        }
#endif // JD_RELAX_CLUSTERS

#ifdef WRITE_KEY_FILES
        write_key_index_file(num, filenr);
#endif // WRITE_KEY_FILES

        VERBOSE(2, "done with snapshot. ");

        All.Ti_lastoutput = All.Ti_Current;

        TIMER_POP(1, "SNAPSHOT");

#ifdef SUBFIND_RESHUFFLE_CATALOGUE
        ENDRUN("Ending run due to SUBFIND_RESHUFFLE_CATALOGUE ");
#endif // SUBFIND_RESHUFFLE_CATALOGUE
    }

    /*
    #ifdef WRITE_KEY_FILES
         domain_Decomposition(0, 0);
    #endif // WRITE_KEY_FILES
    */

#if defined(FOF) && !defined(FOF_LIGHTCONE)
    if (RestartFlag != 4)
    {
        VERBOSE(3, "\ncomputing group catalogue... ");

        fof_fof(num);

        VERBOSE(4, "done with group catalogue. ");
    }
#endif // defined(FOF) && !defined(FOF_LIGHTCONE)

#ifdef POWERSPEC_ON_OUTPUT
    if (RestartFlag != 4)
    {
        VERBOSE(3, "\ncomputing power spectra... ");

        calculate_power_spectra(num, &ntot_type_all[0]);

        VERBOSE(4, "done with power spectra. ");
    }
#endif // POWERSPEC_ON_OUTPUT

#ifdef LT_SEvDbg
    MPI_Reduce(&metals[0], &tot_metals[0], 2 * LT_NMetP + 3, MPI_DOUBLE, MPI_SUM, 0, MYMPI_COMM_WORLD);
    if (ThisTask == 0)
    {
        fprintf(FdMetSumCheck, "@.@ %g ", All.Time);
        for (int i = 0; i < LT_NMetP * 2 + 3; i++)
        {
            fprintf(FdMetSumCheck, " %g ", tot_metals[i] / All.HubbleParam);
        }
        fprintf(FdMetSumCheck, " \n ");
    }
#endif // LT_SEvDbg
}

/**
 * @brief Fills the write buffer with particle data.
 *
 * This function populates the write buffer with data related to particles.
 * It prepares the data based on the specified block number and other parameters.
 * New output blocks can be integrated into the function, allowing for extension
 * of the data writing capabilities.
 *
 * @param blocknr The block number specifying which type of data to write. This
 *                is an enumeration value of type `enum iofields`.
 * @param startindex Pointer to an integer indicating the starting index for
 *                   the data to be written.
 * @param pc The particle count, indicating the number of particles to be
 *           processed.
 * @param type An integer representing the type of particles or data being
 *             handled.
 */
void fill_write_buffer(enum iofields blocknr, int *startindex, int pc, int type)
{
    int pindex;
    MyOutputFloat *fp;
    MyIDType *ip;
    int *ip_int;

#ifdef MAGNETIC
    double a2_inv, gadget2gauss = 1.0;
#endif // MAGNETIC

#ifdef PERIODIC
    MyLongDouble boxSize;
#endif // PERIODIC
    double a3inv = 1, fac1, fac2;

#if defined(OUTPUTCOOLRATE) || defined(OUTPUTCOOLTIME)
    double tcool, u;
#endif

#ifdef LMB_SPECTRAL_CRs
    int Nbin;
#endif // LMB_SPECTRAL_CRs

#if defined(LT_STELLAREVOLUTION) && !defined(GM_MUPPI)
    float Temperature, xclouds;
#endif // defined(LT_STELLAREVOLUTION) && !defined(GM_MUPPI)

#ifdef LT_STELLAREVOLUTION
    int control[LT_NMetP];

#ifdef LT_TRACK_CONTRIBUTES
    Contrib *contribp;
#endif // LT_TRACK_CONTRIBUTES
#endif // LT_STELLAREVOLUTION

    if (All.ComovingIntegrationOn)
    {
        a3inv = 1 / (All.Time * All.Time * All.Time);
        fac1 = 1 / (All.Time * All.Time);
        fac2 = 1 / pow(All.Time, 3 * GAMMA - 2);
#ifdef MAGNETIC
#ifndef MU0_UNITY
        gadget2gauss /= sqrt(All.UnitTime_in_s * All.UnitTime_in_s * All.UnitLength_in_cm / All.UnitMass_in_g /
                             (All.HubbleParam * All.HubbleParam));
#endif // MU0_UNITY
        a2_inv = 1.0 / (All.Time * All.Time);
#endif // MAGNETIC
    }
    else
    {
        a3inv = fac1 = fac2 = 1;
#ifdef MAGNETIC
#ifndef MU0_UNITY
        gadget2gauss /= sqrt(All.UnitTime_in_s * All.UnitTime_in_s * All.UnitLength_in_cm / All.UnitMass_in_g);
#endif // MU0_UNITY
        a2_inv = 1;
#endif // MAGNETIC
    }

#ifdef PMGRID
    double dt_gravkick_pm = 0;
    if (All.ComovingIntegrationOn)
    {
        dt_gravkick_pm = get_gravkick_factor(All.PM_Ti_begstep, All.Ti_Current) -
                         get_gravkick_factor(All.PM_Ti_begstep, (All.PM_Ti_begstep + All.PM_Ti_endstep) / 2);
    }
    else
    {
        dt_gravkick_pm = (All.Ti_Current - (All.PM_Ti_begstep + All.PM_Ti_endstep) / 2) * All.Timebase_interval;
    }
#endif // PMGRID

    fp = (MyOutputFloat *)CommBuffer;

#if defined(LT_SMOOTH_ALLMETALS) || (defined(LT_SMOOTH_Z) && !defined(LT_SMOOTH_ALLMETALS)) ||                         \
    defined(LT_TRACK_CONTRIBUTES) || (defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND))
    float *fp_single = (float *)CommBuffer;
#endif // defined(LT_SMOOTH_ALLMETALS) || (defined(LT_SMOOTH_Z) && !defined(LT_SMOOTH_ALLMETALS)) ||
       // defined(LT_TRACK_CONTRIBUTES) || (defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND))

    ip = (MyIDType *)CommBuffer;
    ip_int = (int *)CommBuffer;
#ifdef LT_TRACK_CONTRIBUTES
    contribp = (Contrib *)CommBuffer;
#endif // LT_TRACK_CONTRIBUTES

    pindex = *startindex;

    switch (blocknr)
    {
    case IO_POS: /* positions */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    MyLongDouble mypos = P[pindex].Pos[k];
#ifdef PERIODIC
                    boxSize = All.BoxSize;
#ifdef LONG_X
                    if (k == 0)
                    {
                        boxSize = All.BoxSize * LONG_X;
                    }
#endif // LONG_X
#ifdef LONG_Y
                    if (k == 1)
                    {
                        boxSize = All.BoxSize * LONG_Y;
                    }
#endif // LONG_Y
#ifdef LONG_Z
                    if (k == 2)
                    {
                        boxSize = All.BoxSize * LONG_Z;
                    }
#endif // LONG_Z
                    while (mypos < 0)
                    {
                        mypos += boxSize;
                    }
                    while (mypos >= boxSize)
                    {
                        mypos -= boxSize;
                    }
#ifdef DS_SHIFT_BOX
                    mypos -= boxSize / 2;
#endif // DS_SHIFT_BOX
#endif // PERIODIC
                    fp[k] = mypos;
                }
                n++;
                fp += 3;
            }
        }
        break;

    case IO_VEL: /* velocities */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
#ifdef SYNCRONIZ_OUTPUT
                for (int k = 0; k < 3; k++)
                {
                    fp[k] = P[pindex].Vel[k];
                }
#else // SYNCRONIZ_OUTPUT
                integertime dt_step = (P[pindex].TimeBin ? (((integertime)1) << P[pindex].TimeBin) : 0);
                double dt_gravkick = 0, dt_hydrokick = 0;
                if (All.ComovingIntegrationOn)
                {
                    dt_gravkick = get_gravkick_factor(P[pindex].Ti_begstep, All.Ti_Current) -
                                  get_gravkick_factor(P[pindex].Ti_begstep, P[pindex].Ti_begstep + dt_step / 2);
                    dt_hydrokick = get_hydrokick_factor(P[pindex].Ti_begstep, All.Ti_Current) -
                                   get_hydrokick_factor(P[pindex].Ti_begstep, P[pindex].Ti_begstep + dt_step / 2);
                }
                else
                {
                    dt_gravkick = dt_hydrokick =
                        (All.Ti_Current - (P[pindex].Ti_begstep + dt_step / 2)) * All.Timebase_interval;
                }

                for (int k = 0; k < 3; k++)
                {
                    fp[k] = P[pindex].Vel[k];

#ifdef SPH_BND_PARTICLES
                    if (P[pindex].ID != 0)
#endif // SPH_BND_PARTICLES
                    {
                        fp[k] += P[pindex].GravAccel[k] * dt_gravkick;
#ifdef PMGRID
                        fp[k] += P[pindex].GravPM[k] * dt_gravkick;
#endif // PMGRID
                        if (P[pindex].Type == type_gas)
                        {
                            fp[k] += SphP[pindex].HydroAccel[k] * dt_hydrokick;
                        }
                    }
                }

#endif // SYNCRONIZ_OUTPUT
                for (int k = 0; k < 3; k++)
                {
                    fp[k] *= sqrt(a3inv);
                }
                n++;
                fp += 3;
            }
        }
        break;

    case IO_ID: /* particle ID */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *ip++ = P[pindex].ID;
                n++;
            }
        }
        break;

    case IO_MASS: /* particle mass */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].Mass;
                n++;
            }
        }
        break;

    case IO_U: /* internal energy */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = DMAX(All.MinEgySpec, SphP[pindex].Entropy / GAMMA_MINUS1 *
                                                 pow(SphP[pindex].Density * a3inv, GAMMA_MINUS1)
#ifdef GT_DUST
                                                 * pow(onem_dustfrac(SphP[pindex].s), GAMMA_MINUS1)
#endif // GT_DUST
                );
                n++;
            }
        }
        break;

    case IO_RHO: /* density */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Density;
                n++;
            }
        }
        break;

    case IO_NE: /* electron abundance */
#if defined(COOLING) || defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        for (int n = 0; n < pc; pindex++)
            if (P[pindex].Type == type)
            {
#if defined(LT_METAL_COOLING_WAL) && defined(FORCE_COMPUTE_NETWORK_ON_OUTPUT)
                /* XXXX GM FIX */
                double ne = 0, nh0 = 0, nHeII = 0;
                double Metallicities[LT_NMet];

                double rho = SphP[pindex].Density * a3inv;
                double fac_entr_to_u = pow(rho, GAMMA_MINUS1) / GAMMA_MINUS1;
                double u = DMAX(All.MinEgySpec, SphP[pindex].Entropy * fac_entr_to_u);

                if (SphP[pindex].elec >= 0 && SphP[pindex].elec <= 2)
                {
                    ne = SphP[pindex].elec;
                }
                else
                {
                    ne = 0;
                    VERBOSE_ALL(1, "Task=%d: WARNING, SphP[%d].elec = %g ", ThisTask, pindex, SphP[pindex].elec);
                }

                set_metallicities(pindex, &Metallicities[0], a3inv);
                u *= All.UnitPressure_in_cgs / All.UnitDensity_in_cgs;
                double temp = convert_u_to_tempMET(u, Redshift, DZ, &Metallicities[0]);

                if (SphP[pindex].Density < 1e-20 || SphP[pindex].Density > 1e20 || temp < 10 || temp > 1e10)
                {
                    VERBOSE_ALL(1, "Task %d: WARNING !!! Something odd when writing Ne into snapfile rho,temp %g,%g ",
                                ThisTask, SphP[pindex].Density, temp);
                    nh0 = ne = 0;
                }
                else
                {
                    nh0 = AbundanceRatios(temp, rho, &ne, &nh0, &nHeII);
                }
                SphP[pindex].elec = ne;

#endif //  defined(LT_METAL_COOLING_WAL) && defined(FORCE_COMPUTE_NETWORK_ON_OUTPUT)
                *fp++ = SphP[pindex].elec;
                n++;
            }
#endif // defined(COOLING) || defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        break;

    case IO_NH: /* neutral hydrogen fraction */
#if defined(COOLING) || defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
                *fp++ = SphP[pindex].HI;
#else // defined(CHEMISTRY) || defined(UM_CHEMISTRY)
                double ne = 0, nh0 = 0;

#if !defined(LT_METAL_COOLING_WAL) || defined(FORCE_COMPUTE_NETWORK_ON_OUTPUT)
                double fac_entr_to_u = pow(SphP[pindex].Density * a3inv, GAMMA_MINUS1) / GAMMA_MINUS1;
                double u = DMAX(All.MinEgySpec, SphP[pindex].Entropy * fac_entr_to_u);
#endif // !defined( LT_METAL_COOLING_WAL) || defined(FORCE_COMPUTE_NETWORK_ON_OUTPUT)

                if (SphP[pindex].elec >= 0 && SphP[pindex].elec <= 2)
                {
                    ne = SphP[pindex].elec;
                }
                else
                {
                    ne = 0;
                    VERBOSE_ALL(1, "Task=%d: WARNING, SphP[%d].elec = %g ", ThisTask, pindex, SphP[pindex].elec);
                }

#ifndef LT_METAL_COOLING_WAL
                double nHeII = 0;
                AbundanceRatios(u, SphP[pindex].Density * a3inv, &ne, &nh0, &nHeII);
#else // LT_METAL_COOLING_WAL
#ifdef FORCE_COMPUTE_NETWORK_ON_OUTPUT
                double nHeII = 0;
                double Metallicities[LT_NMet];
                double rho = SphP[pindex].Density * a3inv;

                set_metallicities(pindex, &Metallicities[0], a3inv);
                u *= All.UnitPressure_in_cgs / All.UnitDensity_in_cgs;
                double temp = convert_u_to_tempMET(u, Redshift, DZ, &Metallicities[0]);

                if (SphP[pindex].Density < 1e-20 || SphP[pindex].Density > 1e20 || temp < 10 || temp > 1e10)
                {
                    VERBOSE_ALL(1, "Task %d: WARNING !!! Something odd when writing Ne into snapfile rho,temp %g,%g ",
                                ThisTask, SphP[pindex].Density, temp);
                    nh0 = ne = 0;
                }
                else
                {
                    nh0 = AbundanceRatios(temp, rho, &ne, &nh0, &nHeII);
                }
#endif // FORCE_COMPUTE_NETWORK_ON_OUTPUT
#endif // LT_METAL_COOLING_WAL

                *fp++ = (MyOutputFloat)nh0;
#endif
                n++;
            }
        }
#endif
        break;

    case IO_HII: /* ionized hydrogen abundance */
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].HII;
                n++;
            }
        }
#endif // defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        break;

    case IO_HeI: /* neutral Helium */
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].HeI;
                n++;
            }
        }
#endif //  defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        break;

    case IO_HeII: /* ionized Heluum */
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].HeII;
                n++;
            }
        }
#endif // defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        break;

    case IO_HeIII: /* double ionised Helium */
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].HeIII;
                n++;
            }
        }
#endif // defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        break;

    case IO_H2I: /* H2 molecule */
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].H2I;
                n++;
            }
        }
#endif // defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        break;

    case IO_H2II: /* ionised H2 molecule */
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].H2II;
                n++;
            }
        }
#endif // defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        break;

    case IO_HM: /* H minus */
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].HM;
                n++;
            }
        }
#endif // defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        break;

    case IO_HD: /* HD */
#ifdef UM_CHEMISTRY
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].HD;
                n++;
            }
        }
#endif // UM_CHEMISTRY
        break;

    case IO_DI: /* deuterium */
#ifdef UM_CHEMISTRY
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].DI;
                n++;
            }
        }
#endif // UM_CHEMISTRY
        break;

    case IO_DII: /* deuteriumII */
#ifdef UM_CHEMISTRY
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].DII;
                n++;
            }
        }
#endif // UM_CHEMISTRY
        break;

    case IO_HeHII: /* HeH+ */
#ifdef UM_CHEMISTRY
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].HeHII;
                n++;
            }
        }
#endif // UM_CHEMISTRY
        break;

    case IO_HSML: /* SPH smoothing length */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].Hsml;
                n++;
            }
        }
        break;

    case IO_SFR: /* star formation rate */
#ifdef SFR
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
#if !defined(LT_STELLAREVOLUTION) || defined(GM_MUPPI)
                *fp++ = get_starformation_rate(pindex);
#else // !defined(LT_STELLAREVOLUTION) || defined(GM_MUPPI)
                *fp++ = get_starformation_rate(pindex, &Temperature, &xclouds);
#endif // !defined(LT_STELLAREVOLUTION) || defined(GM_MUPPI)
                n++;
            }
        }
#endif // SFR
        break;

    case IO_AGE: /* stellar formation time */
#ifdef STELLARAGE
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                if (P[pindex].Type == type_star)
                {
                    *fp++ = MPP(pindex).StellarAge;
                }

#ifdef BLACK_HOLES
                if (P[pindex].Type == type_bh)
                {
                    *fp++ = BPP(pindex).StellarAge;
                }
#endif // BLACK_HOLES
                n++;
            }
        }
#endif // STELLARAGE
        break;

    case IO_HSMS: /* smoothing length for star particles */
#ifdef SUBFIND
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].DM_Hsml;
                n++;
            }
        }
#endif // SUBFIND
        break;

    case IO_ACRS: /* accreation length for star particles */
#ifdef LT_STELLAREVOLUTION
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].Hsml;
                n++;
            }
        }
#endif // LT_STELLAREVOLUTION
        break;

    case IO_Z: /* gas and star metallicity */
#ifdef METALS
#ifndef CS_MODEL
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].Metallicity;
                n++;
            }
        }
#else
        for (int n = 0; n < pc; pindex++)
            if (P[pindex].Type == type)
            {
                if (type == 0)
                {
                    if (SphP[pindex].Zm[0] <= 0 || SphP[pindex].Zm[6] <= 0)
                    {
                        ENDRUN("NEGATIVE METALLICITY: H=%7.3e, He=%7.3e\n", SphP[pindex].Zm[6], SphP[pindex].Zm[0]);
                    }
                    for (int k = 0; k < 12; k++)
                        *fp++ = SphP[pindex].Zm[k];
                }
                else if (type == 4)
                {
                    if (STP(pindex).Zm[0] <= 0 || STP(pindex).Zm[6] <= 0)
                    {
                        ENDRUN("NEGATIVE METALLICITY: H=%7.3e, He=%7.3e\n", STP(pindex).Zm[6], STP(pindex).Zm[0]);
                    }
                    for (int k = 0; k < 12; k++)
                        *fp++ = STP(pindex).Zm[k];
                }
                else
                {
                    ENDRUN("Trying to output metallicity of dark matter particles?!\n");
                }

                n++;
            }
#endif // CS_MODEL
#endif // METALS
        break;

    case IO_POT: /* gravitational potential */
#if defined(OUTPUTPOTENTIAL) || defined(SUBFIND_RESHUFFLE_AND_POTENTIAL)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].Potential;
                n++;
            }
        }
#endif // defined(OUTPUTPOTENTIAL)  || defined(SUBFIND_RESHUFFLE_AND_POTENTIAL)
        break;

    case IO_PHIDOT: /* gravitational potential dt */
#ifdef PHIDOT
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].PhiDot;
                n++;
            }
        }
#endif // PHIDOT
        break;

    case IO_ACCEL: /* acceleration */
#ifdef OUTPUTACCELERATION
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    fp[k] = fac1 * P[pindex].GravAccel[k];
                }
#ifdef PMGRID
                for (int k = 0; k < 3; k++)
                {
                    fp[k] += fac1 * P[pindex].GravPM[k];
                }
#endif // PMGRID

                if (P[pindex].Type == type_gas)
                {
                    for (int k = 0; k < 3; k++)
                    {
                        fp[k] += fac2 * SphP[pindex].HydroAccel[k];
                    }
                }
                fp += 3;
                n++;
            }
        }
#endif // OUTPUTACCELERATION
        break;

    case IO_DTENTR: /* rate of change of entropy */
#ifdef OUTPUTCHANGEOFENTROPY
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].DtEntropy;
                n++;
            }
        }
#endif // OUTPUTCHANGEOFENTROPY
        break;

    case IO_STRESSDIAG: /* Diagonal components of viscous shear tensor */
#ifdef OUTPUTSTRESS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                    fp[k] = SphP[pindex].StressDiag[k];
                fp += 3;
                n++;
            }
        }
#endif // OUTPUTSTRESS
        break;

    case IO_STRESSOFFDIAG: /* Offdiagonal components of viscous shear tensor */
#ifdef OUTPUTSTRESS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                    fp[k] = SphP[pindex].StressOffDiag[k];
                fp += 3;
                n++;
            }
        }
#endif // OUTPUTSTRESS
        break;

    case IO_STRESSBULK: /* Viscous bulk tensor */
#ifdef OUTPUTBULKSTRESS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].StressBulk;
                n++;
            }
        }
#endif // OUTPUTBULKSTRESS
        break;

    case IO_DELAYTIME:
#ifdef WINDS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].DelayTime;
                n++;
            }
        }
#endif // WINDS
        break;

    case IO_DECOUPLE_TIME_AGN:
#ifdef PB_BH_KIN_FEED_DECOUPLE_WIND
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].DecoupleTime_AGN;
                n++;
            }
        }
#endif // PB_BH_KIN_FEED_DECOUPLE_WIND
        break;

    case IO_SHEARCOEFF: /* Shear viscosity coefficient */
#ifdef OUTPUTSHEARCOEFF
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].shear_visc_coeff;
                n++;
            }
        }
#endif // OUTPUTSHEARCOEFF
        break;

    case IO_PRESSURE_ANISO: /* Pressure anisotropy */
#ifdef OUTPUT_PRESSURE_ANISO
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].P_aniso;
                n++;
            }
        }
#endif // PRESSURE_ANISO
        break;

    case IO_ENERGY_VISC: /* Viscous heating */
#ifdef OUTPUT_ENERGY_VISC
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].visc_E;
                n++;
            }
        }
#endif // ENERGY_VISC
        break;

    case IO_TSTP: /* timestep  */
#ifdef OUTPUTTIMESTEP
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = (P[pindex].TimeBin ? (((integertime)1) << P[pindex].TimeBin) : 0) * All.Timebase_interval;
                n++;
            }
        }
#endif // OUTPUTTIMESTEP
        break;

    case IO_BFLD: /* magnetic field  */
#ifdef MAGNETIC
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    *fp++ = (SphP[pindex].BPred[k] * a2_inv * gadget2gauss);
                }
                n++;
            }
        }
#endif // MAGNETIC
        break;

    case IO_GRADU: /* gradU from TIME_DEP_ART_COND  */
#ifdef TIME_DEP_ART_COND
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    *fp++ = SphP[pindex].GradA[k];
                }
                n++;
            }
        }
#endif // TIME_DEP_ART_COND
        break;

    case IO_DBDT: /* rate of change of magnetic field  */
#ifdef DBOUTPUT
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    *fp++ = (SphP[pindex].DtB[k] * a2_inv * gadget2gauss);
                }
                n++;
            }
        }
#endif // DBOUTPUT
        break;

    case IO_VRMS: /* turbulent velocity around mean */
#ifdef JD_VTURB
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Vrms * sqrt(a3inv);
                n++;
            }
        }
#endif // JD_VTURB
        break;

    case IO_VBULK: /* mean velocity in kernel */
#ifdef JD_VTURB
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    *fp++ = SphP[pindex].Vbulk[k] * sqrt(a3inv);
                }
                n++;
            }
        }
#endif // JD_VTURB
        break;

    case IO_VTAN: /* turbulent velocity around mean, tangential part */
#ifdef JD_DECOMPOSE_VTURB
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Vtan * sqrt(a3inv);
                n++;
            }
        }
#endif // JD_DECOMPOSE_VTURB
        break;

    case IO_VRAD: /* turbulent velocity around mean, radial part */
#ifdef JD_DECOMPOSE_VTURB
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Vrad * sqrt(a3inv);
                n++;
            }
        }
#endif // JD_DECOMPOSE_VTURB
        break;

    case IO_MAINHALO: /* Subhalo Level  */
#if defined(KD_MAIN_HALO) && defined(SUBFIND)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *ip_int++ = P[pindex].SubLevel;
                n++;
            }
        }
#endif // KD_MAIN_HALO && SUBFIND
        break;

    case IO_TRUENGB: /* True Number of Neighbours  */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *ip_int++ = P[pindex].TrueNGB;
                n++;
            }
        }
        break;

    case IO_WNGB: /* True Number of Neighbours  */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].NumNgb;
                n++;
            }
        }
        break;

    case IO_DPP: /* Reacceleration Coefficient */
#if (defined(JD_DPP) || defined(LMB_DPP))
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Dpp;
                n++;
            }
        }
#endif // (defined(JD_DPP) || defined(LMB_DPP))
        break;

    case IO_VDIV: /* Divergence of Vel */
#ifdef OUTPUT_DIV_CURL
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].DivVel;
                n++;
            }
        }
#endif // OUTPUT_DIV_CURL
        break;

    case IO_VROT: /* Velocity Curl */
#ifdef OUTPUT_DIV_CURL
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].CurlVel;
                n++;
            }
        }
#endif // OUTPUT_DIV_CURL
        break;

    case IO_VORT: /* Vorticity */
#ifdef OUTPUT_VORTICITY
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Rot[0];
                *fp++ = SphP[pindex].Rot[1];
                *fp++ = SphP[pindex].Rot[2];
                n++;
            }
        }
#endif // OUTPUT_VORTICITY
        break;

    case IO_GRADIENT_ORDER: /* Velocity Curl */
#ifdef OUTPUT_GRADIENT_ORDER
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].GradientOrder;
                n++;
            }
        }
#endif // OUTPUT_GRADIENT_ORDER
        break;

    case IO_GRADIENT_DISTANCEMATRIX:
#ifdef OUTPUT_GRADIENT_MATRICES
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int xdim = 0; xdim < 3; xdim++)
                {
                    for (int ydim = 0; ydim < 3; ydim++)
                    {
                        *fp++ = SphP[pindex].DistanceMatrix[xdim][ydim];
                    }
                }
                n++;
            }
        }
#endif // OUTPUT_GRADIENT_MATRICES
        break;

    case IO_GRADIENT_VELOCITYMATRIX:
#ifdef OUTPUT_GRADIENT_MATRICES
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int xdim = 0; xdim < 3; xdim++)
                {
                    for (int ydim = 0; ydim < 3; ydim++)
                    {
                        *fp++ = SphP[pindex].dVelMatrix[xdim][ydim];
                    }
                }
                n++;
            }
        }
#endif // OUTPUT_GRADIENT_MATRICES
        break;

    case IO_DIVB: /* divergence of magnetic field  */
#ifdef MAGNETIC
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = (SphP[pindex].divB * a2_inv * gadget2gauss);
                n++;
            }
        }
#endif // MAGNETIC
        break;

    case IO_ABVC: /* artificial viscosity of particle  */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].alpha;
                n++;
            }
        }
        break;

    case IO_ABVR: /* artificial viscosity of particle  */
#if (TIME_DEP_ART_VISC > 0) && defined(ART_VISC_DEBUG)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].visc_R;
                n++;
            }
        }
#endif // (TIME_DEP_ART_VISC > 0 && defined)(ART_VISC_DEBUG)
        break;

    case IO_ABVH: /* artificial viscosity of particle  */
#if (TIME_DEP_ART_VISC > 0) && defined(ART_VISC_DEBUG)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].h2A;
                n++;
            }
        }
#endif // TIME_DEP_ART_VISC && defined(ART_VISC_DEBUG)
        break;

    case IO_ACVC: /* artificial conductivity of particle  */
#ifdef TIME_DEP_ART_COND
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Calpha;
                n++;
            }
        }
#endif // TIME_DEP_ART_COND
        break;

    case IO_AMDC: /* artificial magnetic dissipation of particle  */
#ifdef TIME_DEP_MAGN_DISP
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Balpha;
                n++;
            }
        }
#endif // TIME_DEP_MAGN_DISP
        break;

    case IO_PHI: /* divBcleaning fuction of particle  */
#ifdef OUTPUT_TRICCO
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = (SphP[pindex].PsiPred * a2_inv * gadget2gauss);
                n++;
            }
        }
#endif // DIVBCLEANING_TRICCO
#ifdef OUTPUTDEDNER
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = (SphP[pindex].PhiPred * a2_inv * gadget2gauss);
                n++;
            }
        }
#endif // OUTPUTDEDNER
        break;

    case IO_XPHI: /* Cold fraction in SF  */
#if defined(MAGNETIC) && defined(SFR)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].XColdCloud;
                n++;
            }
        }
#endif // defined(MAGNETIC) && defined(SFR)
        break;

    case IO_GRADPSI: /* divBcleaning function of particle  */
#ifdef OUTPUT_TRICCO
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    *fp++ = (SphP[pindex].GradPsi[k] * a2_inv * gadget2gauss);
                }
                n++;
            }
        }
#endif
        break;

    case IO_GRADPHI: /* divBcleaning fuction of particle  */
#ifdef OUTPUTDEDNER
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    *fp++ = (SphP[pindex].GradPhi[k] * a2_inv * gadget2gauss);
                }
                n++;
            }
        }
#endif // OUTPUTDEDNER
        break;

    case IO_ROTB: /* rot of magnetic field  */
#ifdef OUTPUT_ROTB
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    *fp++ = (SphP[pindex].RotB[k] * a2_inv * gadget2gauss);
                }
                n++;
            }
        }
#endif // OUTPUT_ROTB
        break;

    case IO_SROTB: /* smoothed rot of magnetic field  */
#ifdef OUTPUT_SROTB
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    *fp++ = (SphP[pindex].SmoothedRotB[k] * a2_inv * gadget2gauss);
                }
                n++;
            }
        }
#endif // OUTPUT_SROTB
        break;

    case IO_COOLRATE: /* current cooling rate of particle  */
#ifdef OUTPUTCOOLRATE
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
#ifdef OLD_CODE
                double ne = SphP[pindex].elec;

                /* get cooling time */
                // u = SphP[pindex].Entropy / GAMMA_MINUS1 * pow(SphP[pindex].d.Density * a3inv, GAMMA_MINUS1);
                double a3inv, meanweight;
                double x, y, tsfr, tcool, factorEVP, egyhot = 0, EgySpecCold, EgySpecSN;
                if (All.ComovingIntegrationOn)
                {
                    a3inv = 1 / (All.Time * All.Time * All.Time);
                }
                else
                {
                    a3inv = 1.;
                }

                meanweight = 4 / (1 + 3 * HYDROGEN_MASSFRAC); /* note: assuming NEUTRAL GAS */

                EgySpecCold = 1e3 / meanweight * (1.0 / GAMMA_MINUS1) * (BOLTZMANN / PROTONMASS);
                EgySpecCold *= All.UnitMass_in_g / All.UnitEnergy_in_cgs;

                meanweight = 4 / (8 - 5 * (1 - HYDROGEN_MASSFRAC)); /* note: assuming FULL ionization */

                EgySpecSN = 1e8 / meanweight * (1.0 / GAMMA_MINUS1) * (BOLTZMANN / PROTONMASS);
                EgySpecSN *= All.UnitMass_in_g / All.UnitEnergy_in_cgs;
                if (P[pindex].Type == 0)
                {
                    double rho_threshold;
#ifdef EB_SFR_MAGNETIC
                    rho_threshold = SphP[pindex].DensityThreshold;
#else // EB_SFR_MAGNETIC
                    rho_threshold = All.PhysDensThresh;
#endif // EB_SFR_MAGNETIC
                    if (SphP[pindex].Density * a3inv >= rho_threshold)
                    {
                        factorEVP = pow(SphP[pindex].Density * a3inv / rho_threshold, -0.8) * All.FactorEVP;

                        egyhot = EgySpecSN / (1 + factorEVP) + EgySpecCold;
                    }
                    else
                    {
                        u = SphP[pindex].Entropy / GAMMA_MINUS1 * pow(SphP[pindex].Density * a3inv, GAMMA_MINUS1);
                        egyhot = u;
                    }
                }

#ifndef LT_METAL_COOLING
                tcool = GetCoolingTimeSTD(egyhot, SphP[pindex].Density * a3inv, &ne);
#else // LT_METAL_COOLING

#ifndef LT_METAL_COOLING_on_SMOOTH_Z
                Zcool = get_metallicity_solarunits(get_metallicity(pindex, Iron));
#else // LT_METAL_COOLING_on_SMOOTH_Z
                if ((metalmass = get_metalmass(SphP[pindex].Metals)) > 0)
                {
                    Zcool = get_metallicity_solarunits(SphP[pindex].Zsmooth * SphP[pindex].Metals[Iron] / metalmass);
                }
                else
                {
                    Zcool = NO_METAL;
                }
#endif // LT_METAL_COOLING_on_SMOOTH_Z

#ifndef UM_CHEMISTRY
#ifdef UM_MET_IN_LT_COOLING
                /* :: This consider the possibility to include low T metal cooling without using non-eq calculations
                 * (only in Luca's cooling):: */
                um_ZsPoint = SphP[pindex].Metals;
                um_mass = P[pindex].Mass;
                //      printf("::: set um_ZsPoint  ");
                /*
                   printf(" um_ZsPoint[Iron] %g  ", um_ZsPoint[Iron]);
                   printf(" um_ZsPoint[Oxygen]  %g  ", um_ZsPoint[Oxygen]);
                   printf(" um_ZsPoint[Silicon] %g  ", um_ZsPoint[Silicon]);
                   printf(" um_ZsPoint[Carbon]  %g  ", um_ZsPoint[Carbon]);
                 */
#endif // UM_MET_IN_LT_COOLING
                tcool = GetCoolingTimeZ(u, SphP[pindex].Density * a3inv, &ne, Zcool);
#else // UM_CHEMISTRY
                tcool = Um_GetCoolingTime(u, SphP[pindex].Density * a3inv, &ne, Zcool, pindex);
#endif // UM_CHEMISTRY
                tcool = GetCoolingTimeSTD(u, SphP[pindex].Density * a3inv, &ne);
#endif // LT_METAL_COOLING
                /* convert cooling time with current thermal energy to du/dt */
                if (tcool != 0)
                {
                    *fp++ = u / tcool;
                }
                else
                {
                    *fp++ = 0;
                }
#else // OLD_CODE
                coolingdata_in in;
                coolingdata_out out;

                particle2in_cooling(&in, pindex);
                double tcool = cl_GetCoolingTimeAll(in, &out);

                *fp++ = (float)out.LambdaNet;
#endif // OLD_CODE
                n++;
            }
        }
#endif // OUTPUTCOOLRATE
        break;

    case IO_COOLTIME: /* current cooling time of the particle  */
#ifdef OUTPUTCOOLTIME
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                coolingdata_in in;
                coolingdata_out out;

                particle2in_cooling(&in, pindex);
                double tcool = cl_GetCoolingTimeAll(in, &out);

                *fp++ = (float)tcool;
                n++;
            }
        }
#endif // OUTPUTCOOLTIME
        break;

    case IO_CONDRATE: /* current heating/cooling due to thermal conduction  */
        break;

    case IO_DENN: /* density normalization factor */
#ifdef OUTPUTDENSNORM
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Density;
                n++;
            }
        }
#endif // OUTPUTDENSNORM
        break;

    case IO_LMBCR_pNORM:
#ifdef LMB_CR_PROTONS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (Nbin = 0; Nbin < LMB_CR_PROTONS; Nbin++)
                {
                    fp[Nbin] =
                        log10(SphP[pindex].CRpNorm[Nbin]); // caution! IO for norm as log10(norm) to avoid overflow!
                }
                n++;
                fp += LMB_CR_PROTONS;
            }
        }
#endif
        break;

    case IO_LMBCR_eNORM:
#ifdef LMB_CR_ELECTRONS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (Nbin = 0; Nbin < LMB_CR_ELECTRONS; Nbin++)
                {
                    fp[Nbin] =
                        log10(SphP[pindex].CReNorm[Nbin]); // caution! IO for norm as log10(norm) to avoid overflow!
                }
                n++;
                fp += LMB_CR_ELECTRONS;
            }
        }
#endif // LMB_CR_ELECTRONS
        break;

    case IO_LMBCR_pSLOPE:
#ifdef LMB_CR_PROTONS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (Nbin = 0; Nbin < LMB_CR_PROTONS; Nbin++)
                    fp[Nbin] = SphP[pindex].CRpSlope[Nbin];
                n++;
                fp += LMB_CR_PROTONS;
            }
        }
#endif // LMB_CR_PROTONS
        break;

    case IO_LMBCR_eSLOPE:
#ifdef LMB_CR_ELECTRONS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (Nbin = 0; Nbin < LMB_CR_ELECTRONS; Nbin++)
                    fp[Nbin] = SphP[pindex].CReSlope[Nbin];
                n++;
                fp += LMB_CR_ELECTRONS;
            }
        }
#endif // LMB_CR_ELECTRONS
        break;

    case IO_LMBCR_pCUT:
#ifdef LMB_CR_PROTONS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].CRpCut;
                n++;
            }
        }
#endif // LMB_CR_PROTONS
        break;

    case IO_LMBCR_eCUT:
#ifdef LMB_CR_ELECTRONS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].CReCut;
                n++;
            }
        }
#endif // LMB_CR_ELECTRONS
        break;

    case IO_LMBCR_pPRESSURE:
#ifdef LMB_SPECTRAL_CRs
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].CRpPressure;
                n++;
            }
        }
#endif // LMB_SPECTRAL_CRs
        break;

    case IO_LMBCR_ePRESSURE:
#ifdef LMB_SPECTRAL_CRs
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].CRePressure;
                n++;
            }
        }
#endif // LMB_SPECTRAL_CRs
        break;

    case IO_LMBCR_eSYNCHROTRON:
#ifdef LMB_CR_OUTPUT_SYNCHROTRON
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int i_nu = 0; i_nu < 8; i_nu++)
                {
                    *fp++ = log10(SphP[pindex].SynchEmissivity[i_nu]);
                }
                n++;
            }
        }
#endif // LMB_CR_OUTPUT_SYNCHROTRON
        break;

    case IO_CRP_pmax: /* density Old */
#ifdef LMB_CRs_CALCULATE_P_MAX
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].CRPpmax;
                n++;
            }
        }
#endif // LMB_CRs_CALCULATE_P_MAX
        break;

    case IO_RHO_OLD: /* density Old */
#ifdef READ_RHO_OLD
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].DensityOld;
                n++;
            }
        }
#endif // READ_RHO_OLD
        break;

    case IO_BHMASS:
#ifdef BLACK_HOLES
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = BPP(pindex).BH_Mass;
                n++;
            }
        }
#endif // BLACK_HOLES
        break;

    case IO_BHMDOT:
#ifdef BLACK_HOLES
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = BPP(pindex).BH_Mdot;
                n++;
            }
        }
#endif // BLACK_HOLES
        break;

    case IO_BH_Kin_ConeAxis:
#if (defined(BLACK_HOLES) && defined(PB_BH_KIN_EJECT_PART_INSIDE_CONE))
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    *fp++ = BPP(pindex).UnitVector_AGN_Wind[k];
                }
                n++;
            }
        }
#endif // BLACK_HOLES && PB_BH_KIN_EJECT_PART_INSIDE_CONE
        break;

    case IO_BHPROGS:
#ifdef BLACK_HOLES
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *ip_int++ = BPP(pindex).BH_CountProgs;
                n++;
            }
        }
#endif // BLACK_HOLES
        break;

    case IO_BHMRAD:
        break;

    case IO_ACRB:
#ifdef BLACK_HOLES
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].Hsml;
                n++;
            }
        }
#endif // BLACK_HOLES
        break;

    case IO_BHSPIN:
#if defined(BLACK_HOLES) && defined(LS_BLACK_HOLES_SPIN_EVOLUTION)
        for (int n = 0; n < pc; pindex++)
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                    *fp++ = BPP(pindex).BH_Spin[k];
                n++;
            }
#endif // defined(BLACK_HOLES) && defined(LS_BLACK_HOLES_SPIN_EVOLUTION)
        break;

    case IO_BHETADISK:
#if defined(BLACK_HOLES) && defined(LS_BLACK_HOLES_SPIN_EVOLUTION)
        for (int n = 0; n < pc; pindex++)
            if (P[pindex].Type == type)
            {
                *fp++ = BPP(pindex).BH_EtaDisk;
                n++;
            }
#endif // defined(BLACK_HOLES) && defined(LS_BLACK_HOLES_SPIN_EVOLUTION)
        break;

    case IO_MAXSIGNALVEL:
#ifdef OUTPUTMAXSIGVEL
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].MaxSignalVel;
                n++;
            }
        }
#endif // OUTPUTMAXSIGVEL
        break;

    case IO_MACH:
#ifdef SHOCKFINDER
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Shock_Mach;
                n++;
            }
        }
#endif // SHOCKFINDER
        break;

    case IO_SHSPEED:
#ifdef SHOCKFINDER
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Shock_Speed;
                n++;
            }
        }
#endif // SHOCKFINDER
        break;

    case IO_SHCOMPRESS:
#ifdef SHOCKFINDER
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Shock_Compress;
                n++;
            }
        }
#endif // SHOCKFINDER
        break;

    case IO_SHNORMAL:
#ifdef SHOCKFINDER
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                    *fp++ = (SphP[pindex].Shock_N1[k]);
                n++;
            }
        }
#endif // SHOCKFINDER
        break;

    case IO_SHRHOUP:
#ifdef SHOCKFINDER_RECONSTRUCT
        for (int n = 0; n < pc; pindex++)
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Shock_Up_Rho;
                n++;
            }
#endif
        break;

    case IO_SHPRESUP:
#ifdef SHOCKFINDER_RECONSTRUCT
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Shock_Up_Pressure;
                n++;
            }
        }
#endif // SHOCKFINDER_RECONSTRUCT
        break;

    case IO_SHPRESDOWN:
#ifdef SHOCKFINDER_RECONSTRUCT
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Shock_Down_Pressure;
                n++;
            }
        }
#endif // SHOCKFINDER_RECONSTRUCT
        break;

    case IO_SHVELUP:
#ifdef SHOCKFINDER_RECONSTRUCT
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = sqrt(SphP[pindex].Shock_Up_V1[0] * SphP[pindex].Shock_Up_V1[0] +
                             SphP[pindex].Shock_Up_V1[1] * SphP[pindex].Shock_Up_V1[1] +
                             SphP[pindex].Shock_Up_V1[2] * SphP[pindex].Shock_Up_V1[2]);
                n++;
            }
        }
#endif // SHOCKFINDER_RECONSTRUCT
        break;

    case IO_SHVELDOWN:
#ifdef SHOCKFINDER_RECONSTRUCT
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = sqrt(SphP[pindex].Shock_Down_V1[0] * SphP[pindex].Shock_Down_V1[0] +
                             SphP[pindex].Shock_Down_V1[1] * SphP[pindex].Shock_Down_V1[1] +
                             SphP[pindex].Shock_Down_V1[2] * SphP[pindex].Shock_Down_V1[2]);
                n++;
            }
        }
#endif // SHOCKFINDER_RECONSTRUCT
        break;

    case IO_MACH_ALFVEN:
#if defined(SHOCKFINDER) && defined(MAGNETIC)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Shock_Mach_Alfven;
                n++;
            }
        }
#endif // defined(SHOCKFINDER) && defined(MAGNETIC)
        break;

    case IO_SHALFVENDOWN:
#if defined(LMB_NLDSA_SLOPE) && defined(SHOCKFINDER_RECONSTRUCT)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Shock_Down_Alfven;
                n++;
            }
        }
#endif // defined(SHOCKFINDER_MAGNETIC) && defined(SHOCKFINDER_RECONSTRUCT)
        break;

    case IO_SHALFVENUP:
#if defined(MAGNETIC) && defined(SHOCKFINDER_RECONSTRUCT)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Shock_Up_Alfven;
                n++;
            }
        }
#endif // defined(SHOCKFINDER_MAGNETIC) && defined(SHOCKFINDER_RECONSTRUCT)
        break;

    case IO_SHOBLIQUITY:
#if defined(SHOCKFINDER) && defined(MAGNETIC)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Shock_Obliquity;
                n++;
            }
        }
#endif // defined(SHOCKFINDER) && defined(MAGNETIC)
        break;

    case IO_DMHSML:
#if defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp_single++ = P[pindex].DM_Hsml;
                n++;
            }
        }
#endif // defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        break;

    case IO_DMDENSITY:
#if defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp_single++ = P[pindex].u.DM_Density;
                n++;
            }
        }
#endif // defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        break;

    case IO_DMVELDISP:
#if defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp_single++ = P[pindex].v.DM_VelDisp;
                n++;
            }
        }
#endif // defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        break;

#ifdef GM_MUPPI
    case IO_FB_M_H: /* particle hot mass */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].M_h;
                n++;
            }
        }
        break;

    case IO_FB_M_C: /* particle cold mass */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].M_c;
                n++;
            }
        }
        break;

    case IO_FB_M_MO: /* particle molecular mass */
#ifdef MV_OUTPUT_MMOL
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Fcoll * SphP[pindex].M_c;
                n++;
            }
        }
#endif
        break;

    case IO_FB_E_H: /* particle hot energy */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].E_h * All.UnitEnergy_in_cgs / 1.e50;
                n++;
            }
        }
        break;

    case IO_FB_M_SF: /* particle SF mass */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].M_sf;
                n++;
            }
        }
        break;

    case IO_FB_MF: /* # timesteps in multiphase */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *ip++ = SphP[pindex].MultiPhase;
                n++;
            }
        }
        break;

    case IO_FB_NMF: /* # times --> multiphase */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *ip++ = SphP[pindex].NMF;
                n++;
            }
        }
        break;

    case IO_FB_EOUT: /* # energy given to surrounding particles */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].E_out * All.UnitEnergy_in_cgs / 1.e50;
                n++;
            }
        }
        break;

    case IO_FB_EREC: /* # energy given to surrounding particles */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].E_rec * All.UnitEnergy_in_cgs / 1.e50;
                n++;
            }
        }
        break;

    case IO_FB_CLOCK: /* # clock to exit MP */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].clock;
                n++;
            }
        }
        break;

    case IO_FB_E_TOT_0: /* # MP energy step i-1 */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].Egy_tot_0 * All.UnitEnergy_in_cgs / 1.e50;
                n++;
            }
        }
        break;

    case IO_FB_TDYN: /* # ccold phase dyn time */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].tdyn;
                n++;
            }
        }
        break;

#ifdef GM_GRADRHO_OUT
    case IO_FB_GRADRHO: /* density gradient */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                    fp[k] = SphP[pindex].GradDens[k];
                n++;
                fp += 3;
            }
        }
        break;
#endif // GM_GRADRHO_OUT

    case IO_FB_EKINREC: /* received kinetic energy */
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    fp[k] = SphP[pindex].Ekin_rec[k];
                    SphP[pindex].Ekin_rec[k] = 0.0;
                }
                n++;
                fp += 3;
            }
        }
        break;

    case IO_FB_TSTARTMP:
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].t_startMP;
                n++;
            }
        }
        break;
#endif // GM_MUPPI

#if defined(GM_DMVELS) && defined(GM_DMVELS_OUTPUT)
    case IO_DM_AVE_VEL:
        for (int n = 0; n < pc; pindex++)
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].DmAveVel / All.Time;
                n++;
            }
        break;
    case IO_DM_AVE_SIG:
        for (int n = 0; n < pc; pindex++)
            if (P[pindex].Type == type)
            {
                MyAtLeastDouble sigma;
                sigma = SphP[pindex].DmAveVel2 - SphP[pindex].DmAveVel * SphP[pindex].DmAveVel;
                if (sigma > 0.)
                    sigma = sqrt(sigma) / All.Time;
                else
                    sigma = 0.;
                *fp++ = sigma;
                n++;
            }

        break;

    case IO_DM_NPART:
        for (int n = 0; n < pc; pindex++)
            if (P[pindex].Type == type)
            {
                *ip++ = SphP[pindex].Ndm;
                n++;
            }
        break;

#endif // defined(GM_DMVELS) && defined(GM_DMVELS_OUTPUT)

    case IO_Zs:
#ifdef LT_STELLAREVOLUTION
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < LT_NMetP; k++)
                    control[k] = 0;
                for (int k = 0; k < LT_NMetP; k++)
                {
                    if (type == 4)
                    {
                        *fp++ = (MyOutputFloat)MetP[P[pindex].pt.MetID].Metals[k];
                    }
                    else
                    {
                        *fp++ = (MyOutputFloat)SphP[pindex].Metals[k];
                    }
                    if (*(fp - 1) > 1)
                    {
                        control[k]++;
                    }
#ifdef LT_SEvDbg
                    metals[k + LT_NMetP * (type == 4)] += *(fp - 1);
                    metals[2 * LT_NMetP + 2] += *(fp - 1);
                    metals[2 * LT_NMetP + (type == 4)] += *(fp - 1);
#endif // LT_SEvDbg
                }
                if (*(fp - 1) > 1)
                {
                    VERBOSE_ALL(2, " ------- [%d][%d] ", ThisTask, pindex);
                    for (int k = 0; k < LT_NMetP; k++)
                    {
                        VERBOSE_ALL(2, " %d ", control[k]);
                    }
                    VERBOSE_ALL(2, "\n");
                }
                n++;
            }
        }
#endif // LT_STELLAREVOLUTION
        break;

    case IO_ContribII:
#ifdef LT_TRACK_CONTRIBUTES
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                if (type == 4)
                {
                    unpack_contrib(MetP[P[pindex].pt.MetID].contrib, fractionII, fractionIa, fractionAGB);
                }
                else
                {
                    unpack_contrib(SphP[pindex].contrib, fractionII, fractionIa, fractionAGB);
                }
                for (int k = 0; k < LT_NMetP; k++)
                {
                    *fp_single++ = fractionII[k];
                }
                n++;
            }
        }
#endif // LT_TRACK_CONTRIBUTES
        break;

    case IO_ContribIa:
#ifdef LT_TRACK_CONTRIBUTES
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                if (type == 4)
                {
                    unpack_contrib(MetP[P[pindex].pt.MetID].contrib, fractionII, fractionIa, fractionAGB);
                }
                else
                {
                    unpack_contrib(SphP[pindex].contrib, fractionII, fractionIa, fractionAGB);
                }
                for (int k = 0; k < LT_NMetP; k++)
                {
                    *fp_single++ = fractionIa[k];
                }
                n++;
            }
        }
#endif // LT_TRACK_CONTRIBUTES
        break;

    case IO_ContribAGB:
#ifdef LT_TRACK_CONTRIBUTES
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                if (type == 4)
                {
                    unpack_contrib(MetP[P[pindex].pt.MetID].contrib, fractionII, fractionIa, fractionAGB);
                }
                else
                {
                    unpack_contrib(SphP[pindex].contrib, fractionII, fractionIa, fractionAGB);
                }
                for (int k = 0; k < LT_NMetP; k++)
                {
                    *fp_single++ = fractionAGB[k];
                }
                n++;
            }
        }
#endif // LT_TRACK_CONTRIBUTES
        break;

    case IO_iMass:
#ifdef LT_STELLAREVOLUTION
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = (MyOutputFloat)MetP[P[pindex].pt.MetID].iMass;
                n++;
            }
        }
#endif // LT_STELLAREVOLUTION
        break;

    case IO_CLDX:
#ifdef LT_STELLAREVOLUTION
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].XColdCloud;
                n++;
            }
        }
#endif // LT_STELLAREVOLUTION
        break;

    case IO_HTEMP:
#ifdef LT_STELLAREVOLUTION
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
#ifdef LT_METAL_COOLING_WAL
                double Metallicities[LT_NMet];
#endif // LT_METAL_COOLING_WAL
                double u = DMAX(All.MinEgySpec, SphP[pindex].Entropy / GAMMA_MINUS1 *
                                                    pow(SphP[pindex].Density * a3inv, GAMMA_MINUS1) *
                                                    All.UnitPressure_in_cgs / All.UnitDensity_in_cgs);
#ifndef LT_METAL_COOLING_WAL
                double Ne = (double)SphP[pindex].elec;
                // double mu = (1 + 4 * yhelium) / (1 + yhelium + SphP[pindex].elec);
                double rho = SphP[pindex].Density * a3inv * All.UnitDensity_in_cgs * All.HubbleParam * All.HubbleParam;
#endif // LT_METAL_COOLING_WAL
                if (SphP[pindex].XColdCloud > 0)
                {
                    u -= SphP[pindex].XColdCloud * All.EgySpecCold; /* obtain the energy density of the hot phase */
                    u /= (1 - SphP[pindex].XColdCloud);
#ifndef LT_METAL_COOLING_WAL
                    rho *= (1 - SphP[pindex].XColdCloud);
#endif // LT_METAL_COOLING_WAL
                }

#ifndef LT_METAL_COOLING_WAL
                *fp++ = (MyFloat)convert_u_to_tempSTD(u, rho, &Ne);
#else // LT_METAL_COOLING_WAL
                set_metallicities(pindex, &Metallicities[0], a3inv);
                Metallicities[HydPos] *= (1 - SphP[pindex].XColdCloud);

                *fp++ = (MyFloat)convert_u_to_tempMET(u, Redshift, DZ, &Metallicities[0]);
#endif // LT_METAL_COOLING_WAL
                n++;
            }
        }
#endif // LT_STELLAREVOLUTION
        break;

    case IO_TEMP:
#ifdef COOLING
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
#ifdef LT_METAL_COOLING_WAL
                double Metallicities[LT_NMet];
#endif // LT_METAL_COOLING_WAL
                double u = DMAX(All.MinEgySpec, SphP[pindex].Entropy / GAMMA_MINUS1 *
                                                    pow(SphP[pindex].Density * a3inv, GAMMA_MINUS1) *
                                                    All.UnitPressure_in_cgs / All.UnitDensity_in_cgs);
#ifndef LT_METAL_COOLING_WAL
                double Ne = (double)SphP[pindex].elec;
                // double mu = (1 + 4 * yhelium) / (1 + yhelium + SphP[pindex].elec);
                double rho = SphP[pindex].Density * a3inv * All.UnitDensity_in_cgs * All.HubbleParam * All.HubbleParam;
                *fp++ = (MyFloat)convert_u_to_tempSTD(u, rho, &Ne);
#else // LT_METAL_COOLING_WAL
                set_metallicities(pindex, &Metallicities[0], a3inv);
                *fp++ = (MyFloat)convert_u_to_tempMET(u, Redshift, DZ, &Metallicities[0]);
#endif // LT_METAL_COOLING_WAL
                n++;
            }
        }
#endif
        break;

    case IO_ZAGE:
#ifdef LT_ZAGE
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                if (type == 0)
                {
                    if (SphP[pindex].ZAgeW > 0)
                    {
#ifndef LT_LOGZAGE
                        *fp++ = SphP[pindex].ZAge / SphP[pindex].ZAgeW;
#else // LT_LOGZAGE
                        *fp++ = exp(10, SphP[pindex].ZAge) / SphP[pindex].ZAgeW;
#endif // LT_LOGZAGE
                    }
                    else
                    {
                        *fp++ = 0;
                    }
                }
                else
                {
                    *fp++ = MetP[P[pindex].pt.MetID].ZAge;
                }
                n++;
            }
        }
#endif // LT_ZAGE
        break;

    case IO_ZAGE_LLV:
#ifdef LT_ZAGE_LLV
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                if (type == 0)
                {
                    if (SphP[pindex].ZAgeW > 0)
                    {
#ifndef LT_LOGZAGE
                        *fp++ = SphP[pindex].ZAge_llv / SphP[pindex].ZAgeW_llv;
#else // LT_LOGZAGE
                        *fp++ = exp(10, SphP[pindex].ZAge_llv) / SphP[pindex].ZAgeW_llv;
#endif // LT_LOGZAGE
                    }
                    else
                    {
                        *fp++ = 0;
                    }
                }
                else
                {
                    *fp++ = MetP[P[pindex].pt.MetID].ZAge_llv;
                }
                n++;
            }
        }
#endif // LT_ZAGE_LLV
        break;

    case IO_CONTRIB:
#ifdef LT_TRACK_CONTRIBUTES
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                if (type == 0)
                {
                    *contribp++ = SphP[pindex].contrib;
                }
                else if (type == 4)
                {
                    *contribp++ = MetP[P[pindex].pt.MetID].contrib;
                }
                n++;
            }
        }
#endif // LT_TRACK_CONTRIBUTES
        break;

    case IO_ZSMOOTH:
#if defined(LT_SMOOTH_Z) && !defined(LT_SMOOTH_ALLMETALS)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp_single++ = SphP[pindex].Zsmooth;
                n++;
            }
        }
#endif // defined(LT_SMOOTH_Z) && !defined(LT_SMOOTH_ALLMETALS)
        break;

    case IO_allZSMOOTH:
#ifdef LT_SMOOTH_ALLMETALS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < LT_NMet; k++)
                {
                    *fp_single++ = SphP[pindex].Zsmooth[k];
                }
                n++;
            }
        }
#endif // LT_SMOOTH_ALLMETALS
        break;

    case IO_AGS_SOFT: /* Adaptive Gravitational Softening: softening */
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTGRAVSOFT)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].AGS_Hsml;
                n++;
            }
        }
#endif // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTGRAVSOFT)
        break;

    case IO_AGS_DENS: /* Adaptive Gravitational Softening: (number) density */
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTGRAVNUMDENS)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].AGS_Density;
                n++;
            }
        }
#endif // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTGRAVNUMDENS)
        break;

    case IO_AGS_ZETA: /* Adaptive Gravitational Softening: zeta */
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTZETA)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].AGS_zeta;
                n++;
            }
        }
#endif // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTZETA)
        break;

    case IO_AGS_OMEGA: /* Adaptive Gravitational Softening: omega */
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTOMEGA)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].AGS_omega;
                n++;
            }
        }
#endif // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTOMEGA)
        break;

    case IO_AGS_NGBS: /* Adaptive Gravitational Softening: neighbours */
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTNGBS)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].AGS_REALNumNgb;
                n++;
            }
        }
#endif // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTNGBS)
        break;

    case IO_AGS_CORR: /* Adaptive Gravitational Softening: correction */
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTCORR)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].AGS_corr;
                n++;
            }
        }
#endif // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTCORR)
        break;

    case IO_GRADENERGY:
#if defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                    fp[k] = SphP[pindex].GradEnergy[k];
                fp += 3;
                n++;
            }
        }
#endif // defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
        break;

    case IO_GRADPRESSURE:
#ifdef AA_OUTPUT_GRADS
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                {
                    fp[k] = SphP[pindex].GradPressure[k];
                }
                fp += 3;
                n++;
            }
        }
#endif // AA_OUTPUT_GRADS
        break;

    case IO_MFM_GRADIENTS_VX:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < mfm_numdims; k++)
                {
                    fp[k] = SphP[pindex].gradW[0][k];
                }
                fp += mfm_numdims;
                n++;
            }
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        break;

    case IO_MFM_GRADIENTS_VY:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        if constexpr (mfm_numdims > 1)
        {
            for (int n = 0; n < pc; pindex++)
            {
                if (P[pindex].Type == type)
                {
                    for (int k = 0; k < mfm_numdims; k++)
                        fp[k] = SphP[pindex].gradW[1][k];
                    fp += mfm_numdims;
                    n++;
                }
            }
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        break;

    case IO_MFM_GRADIENTS_VZ:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        if constexpr (mfm_numdims == 3)
        {
            for (int n = 0; n < pc; pindex++)
            {
                if (P[pindex].Type == type)
                {
                    for (int k = 0; k < mfm_numdims; k++)
                    {
                        fp[k] = SphP[pindex].gradW[2][k];
                    }
                    fp += mfm_numdims;
                    n++;
                }
            }
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && (mfm_numdims == 3)
        break;

    case IO_MFM_GRADIENTS_RHO:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < mfm_numdims; k++)
                {
                    fp[k] = SphP[pindex].gradW[mfm_numdims][k];
                }
                fp += mfm_numdims;
                n++;
            }
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        break;

    case IO_MFM_GRADIENTS_U:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < mfm_numdims; k++)
                {
                    fp[k] = SphP[pindex].gradW[mfm_numdims + 1][k];
                }
                fp += mfm_numdims;
                n++;
            }
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        break;

    case IO_MFM_GRADIENTS_BX:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < mfm_numdims; k++)
                {
                    fp[k] = SphP[pindex].gradW[mfm_numdims + 2][k];
                }
                fp += mfm_numdims;
                n++;
            }
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC)
        break;

    case IO_MFM_GRADIENTS_BY:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < mfm_numdims; k++)
                    fp[k] = SphP[pindex].gradW[mfm_numdims + 3][k];
                fp += mfm_numdims;
                n++;
            }
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC)
        break;

    case IO_MFM_GRADIENTS_BZ:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < mfm_numdims; k++)
                {
                    fp[k] = SphP[pindex].gradW[mfm_numdims + 4][k];
                }
                fp += mfm_numdims;
                n++;
            }
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC)
        break;

    case IO_MFM_GRADIENTS_PHI:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < mfm_numdims; k++)
                {
                    fp[k] = SphP[pindex].gradW[mfm_numdims + 5][k];
                }
                fp += mfm_numdims;
                n++;
            }
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC) &&
       // defined(DIVBCLEANING_DEDNER)
        break;

    case IO_RHOSTAR:
#ifdef GM_STARDENSITY
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].StarDensity;
                n++;
            }
        }
#endif // GM_STARDENSITY
        break;

    case IO_HSMLSTAR:
#ifdef GM_STARDENSITY
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].StarHsml;
                n++;
            }
        }
#endif // GM_STARDENSITY
        break;

    case IO_NEIGHSTAR:
#ifdef GM_STARDENSITY
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                *fp++ = P[pindex].StarNumNgb;
                n++;
            }
        }
#endif // GM_STARDENSITY
        break;

    case IO_DUSTL:
#if defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < LT_NMetP; k++)
                {
                    *fp++ = (MyOutputFloat)SphP[pindex].DustL[k];
                }
                n++;
            }
        }
#endif // defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        break;

    case IO_DUSTS:
#if defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        for (int n = 0; n < pc; pindex++)
        {
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < LT_NMetP; k++)
                {
                    *fp++ = (MyOutputFloat)SphP[pindex].DustS[k];
                }
                n++;
            }
        }
#endif // defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        break;

#ifdef GT_DUST
    case IO_DVEL: /* relative velocity */
        for (int n = 0; n < pc; pindex++)
            if (P[pindex].Type == type)
            {
                for (int k = 0; k < 3; k++)
                    fp[k] = SphP[pindex].DeltaVel[k];
                n++;
                fp += 3;
            }
        break;

    case IO_DFRC: /* dust fraction */
        for (int n = 0; n < pc; pindex++)
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].s;
                n++;
            }
        break;

    case IO_DRAG: /* dust fraction */
        for (int n = 0; n < pc; pindex++)
            if (P[pindex].Type == type)
            {
                *fp++ = SphP[pindex].DragCoefficient;
                n++;
            }
        break;

#endif // GT_DUST

    case IO_LASTENTRY:
        ENDRUN("Last enrty in output list reached.");
        break;
    default:
        VERBOSE(1, "Warning in filling write buffer: case unknown (blocknr = %d)", blocknr);
    }

    *startindex = pindex;
}

/**
 * @brief Determines the size of one data entry in each of the defined blocks for the output file.
 *
 * This function calculates the size, in bytes, of a single data entry within a specific block based on
 * the block number and mode. The size is dependent on both the block type and the mode specified.
 *
 * @param[in] blocknr The block number (of type `enum iofields`) for which the size of a data entry is to be determined.
 * @param[in] mode An integer value that influences the size calculation.
 *                  - If `mode` is non-zero, the size is multiplied by `3 * sizeof(MyInputFloat)`.
 *                  - If `mode` is zero, the size calculation may differ, depending on the block type.
 *
 * @return The size of one data entry in bytes for the given block type and mode.
 */
int get_bytes_per_blockelement(enum iofields blocknr, int mode)
{
    int bytes_per_blockelement = 0;

    switch (blocknr)
    {
    case IO_POS:
    case IO_VEL:
    case IO_ACCEL:
    case IO_VBULK:
    case IO_BH_Kin_ConeAxis:
    case IO_BFLD:
    case IO_GRADU:
    case IO_GRADPSI:
    case IO_GRADPHI:
    case IO_DBDT:
    case IO_ROTB:
    case IO_SROTB:
    case IO_STRESSDIAG:
    case IO_STRESSOFFDIAG:
    case IO_VORT:
    case IO_SHNORMAL:
    case IO_BHSPIN:
    case IO_DVEL:
        if (mode)
        {
            bytes_per_blockelement = 3 * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = 3 * sizeof(MyOutputFloat);
        }
        break;

    case IO_ID:
        bytes_per_blockelement = sizeof(MyIDType);
        break;

    case IO_BHPROGS:
    case IO_TRUENGB:
    case IO_AGS_NGBS:
    case IO_MAINHALO:
        bytes_per_blockelement = sizeof(int);
        break;

    case IO_MASS:
    case IO_SECONDORDERMASS:
    case IO_U:
    case IO_RHO:
    case IO_NE:
    case IO_NH:
    case IO_HII:
    case IO_HeI:
    case IO_HeII:
    case IO_HeIII:
    case IO_H2I:
    case IO_H2II:
    case IO_HM:
    case IO_HD:
    case IO_DI:
    case IO_DII:
    case IO_HeHII:
    case IO_HSML:
    case IO_SFR:
    case IO_AGE:
    case IO_DELAYTIME:
    case IO_DECOUPLE_TIME_AGN:
    case IO_HSMS:
    case IO_ACRS:
    case IO_POT:
    case IO_PHIDOT:
    case IO_DTENTR:
    case IO_STRESSBULK:
    case IO_SHEARCOEFF:
    case IO_PRESSURE_ANISO:
    case IO_ENERGY_VISC:
    case IO_TSTP:
    case IO_DIVB:
    case IO_VRMS:
    case IO_VRAD:
    case IO_VTAN:
    case IO_VDIV:
    case IO_VROT:
    case IO_GRADIENT_ORDER:
    case IO_DPP:
    case IO_ABVC:
    case IO_ABVR:
    case IO_ABVH:
    case IO_ACVC:
    case IO_AMDC:
    case IO_PHI:
    case IO_XPHI:
    case IO_COOLRATE:
    case IO_CONDRATE:
    case IO_COOLTIME:
    case IO_DENN:
    case IO_BHMASS:
    case IO_ACRB:
    case IO_BHMDOT:
    case IO_BHMBUB:
    case IO_BHMINI:
    case IO_BHMRAD:
    case IO_BHETADISK:
    case IO_MACH:
    case IO_SHSPEED:
    case IO_SHRHOUP:
    case IO_MAXSIGNALVEL:
    case IO_SHPRESUP:
    case IO_SHPRESDOWN:
    case IO_SHVELUP:
    case IO_SHVELDOWN:
    case IO_MACH_ALFVEN:
    case IO_SHALFVENUP:
    case IO_SHALFVENDOWN:
    case IO_SHOBLIQUITY:
    case IO_SHCOMPRESS:
    case IO_iMass:
    case IO_CLDX:
    case IO_HTEMP:
    case IO_TEMP:
    case IO_ZSMOOTH:
    case IO_LMBCR_pCUT:
    case IO_LMBCR_eCUT:
    case IO_LMBCR_pPRESSURE:
    case IO_LMBCR_ePRESSURE:
    case IO_RHO_OLD:
    case IO_CRP_pmax:
    case IO_AGS_SOFT:
    case IO_AGS_DENS:
    case IO_AGS_ZETA:
    case IO_AGS_OMEGA:
    case IO_AGS_CORR:
    case IO_WNGB:
    case IO_DFRC:
    case IO_DRAG:
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
        break;
    case IO_RHOSTAR:
    case IO_HSMLSTAR:
    case IO_NEIGHSTAR:
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
        break;
    case IO_LMBCR_pNORM:
    case IO_LMBCR_pSLOPE:
#ifndef LMB_CR_PROTONS
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
        break;
#else // LMB_CR_PROTONS
        if (mode)
        {
            bytes_per_blockelement = LMB_CR_PROTONS * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = LMB_CR_PROTONS * sizeof(MyOutputFloat);
        }
        break;
#endif // LMB_CR_PROTONS

    case IO_LMBCR_eNORM:
    case IO_LMBCR_eSLOPE:
#ifndef LMB_CR_ELECTRONS
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
        break;
#else // LMB_CR_ELECTRONS
        if (mode)
        {
            bytes_per_blockelement = LMB_CR_ELECTRONS * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = LMB_CR_ELECTRONS * sizeof(MyOutputFloat);
        }
        break;
#endif // LMB_CR_ELECTRONS
    case IO_LMBCR_eSYNCHROTRON:
        if (mode)
        {
            bytes_per_blockelement = 8 * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = 8 * sizeof(MyOutputFloat);
        }
        break;

    case IO_DMHSML:
    case IO_DMDENSITY:
    case IO_DMVELDISP:
        bytes_per_blockelement = sizeof(float);
        break;

    case IO_GRADIENT_DISTANCEMATRIX:
    case IO_GRADIENT_VELOCITYMATRIX:
        if (mode)
        {
            bytes_per_blockelement = 9 * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = 9 * sizeof(MyOutputFloat);
        }
        break;

    case IO_FB_M_H:
#ifdef GM_MUPPI
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
#endif // GM_MUPPI
        break;

    case IO_FB_M_C:
#ifdef GM_MUPPI
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
#endif // GM_MUPPI
        break;

    case IO_FB_M_MO:
#if defined(GM_MUPPI) && defined(MV_OUTPUT_MMOL)
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
#endif // defined(GM_MUPPI) && defined(MV_OUTPUT_MMOL)
        break;

    case IO_FB_E_H:
#ifdef GM_MUPPI
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
#endif // GM_MUPPI
        break;

    case IO_FB_M_SF:
#ifdef GM_MUPPI
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
#endif // GM_MUPPI
        break;

    case IO_FB_MF:
#ifdef GM_MUPPI
        bytes_per_blockelement = sizeof(int);
#endif // GM_MUPPI
        break;

    case IO_FB_NMF:
#ifdef GM_MUPPI
        bytes_per_blockelement = sizeof(int);
#endif // GM_MUPPI
        break;

    case IO_FB_EOUT:
#ifdef GM_MUPPI
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
#endif // GM_MUPPI
        break;

    case IO_FB_EREC:
#ifdef GM_MUPPI
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
#endif // GM_MUPPI
        break;

    case IO_FB_CLOCK:
    case IO_FB_E_TOT_0:
    case IO_FB_TDYN:
    case IO_FB_TCOOL:
    case IO_FB_TSTARTMP:
#ifdef GM_MUPPI
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
#endif // GM_MUPPI
        break;

    case IO_FB_EKINREC:
#ifdef GM_MUPPI
        if (mode)
        {
            bytes_per_blockelement = 3 * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = 3 * sizeof(MyOutputFloat);
        }
#endif // GM_MUPPI
        break;

    case IO_FB_GRADRHO:
#if defined(GM_MUPPI) && defined(GM_GRADRHO_OUT)
        if (mode)
        {
            bytes_per_blockelement = 3 * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = 3 * sizeof(MyOutputFloat);
        }
#endif // defined(GM_MUPPI) && defined(GM_GRADRHO_OUT)
        break;

    case IO_DM_AVE_VEL:
    case IO_DM_AVE_SIG:
#ifdef GM_DMVELS_OUTPUT
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
#endif
        break;
    case IO_DM_NPART:
#ifdef GM_DMVELS_OUTPUT
        bytes_per_blockelement = sizeof(int);
#endif
        break;

    case IO_Z:
#ifndef CS_MODEL
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
#else
        if (mode)
        {
            bytes_per_blockelement = 12 * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = 12 * sizeof(MyOutputFloat);
        }
#endif // CS_MODEL
        break;

    case IO_Zs:
#ifdef LT_STELLAREVOLUTION
        if (mode)
        {
            bytes_per_blockelement = LT_NMetP * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = LT_NMetP * sizeof(MyOutputFloat);
        }
#endif // LT_STELLAREVOLUTION
        break;

    case IO_ContribII:
    case IO_ContribIa:
    case IO_ContribAGB:
#ifdef LT_TRACK_CONTRIBUTES
        if (mode)
        {
            bytes_per_blockelement = LT_NMetP * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = LT_NMetP * sizeof(MyOutputFloat);
        }
#endif // LT_TRACK_CONTRIBUTES
        break;

    case IO_allZSMOOTH:
#ifdef LT_SMOOTH_ALLMETALS
        if (mode)
        {
            bytes_per_blockelement = LT_NMetP * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = LT_NMetP * sizeof(MyOutputFloat);
        }
#endif // LT_SMOOTH_ALLMETALS
        break;

    case IO_ZAGE:
    case IO_ZAGE_LLV:
#if defined(LT_ZAGE) || defined(LT_ZAGE_LLV)
        if (mode)
        {
            bytes_per_blockelement = sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = sizeof(MyOutputFloat);
        }
#endif //  defined(LT_ZAGE) || defined(LT_ZAGE_LLV)
        break;

    case IO_CONTRIB:
#ifdef LT_TRACK_CONTRIBUTES
        bytes_per_blockelement = sizeof(Contrib);
#endif // LT_TRACK_CONTRIBUTES
        break;

    case IO_GRADENERGY:
#if defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
        if (mode)
        {
            bytes_per_blockelement = 3 * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = 3 * sizeof(MyOutputFloat);
        }
#endif // defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
        break;

    case IO_GRADPRESSURE:
#ifdef AA_OUTPUT_GRADS
        if (mode)
        {
            bytes_per_blockelement = 3 * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = 3 * sizeof(MyOutputFloat);
        }
#endif // AA_OUTPUT_GRADS
        break;

    case IO_MFM_GRADIENTS_VX:
    case IO_MFM_GRADIENTS_RHO:
    case IO_MFM_GRADIENTS_U:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        if (mode)
        {
            bytes_per_blockelement = mfm_numdims * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = mfm_numdims * sizeof(MyOutputFloat);
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        break;

    case IO_MFM_GRADIENTS_VY:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        if constexpr (mfm_numdims > 1)
        {
            if (mode)
            {
                bytes_per_blockelement = mfm_numdims * sizeof(MyInputFloat);
            }
            else
            {
                bytes_per_blockelement = mfm_numdims * sizeof(MyOutputFloat);
            }
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        break;

    case IO_MFM_GRADIENTS_VZ:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        if constexpr (mfm_numdims == 3)
        {
            if (mode)
            {
                bytes_per_blockelement = mfm_numdims * sizeof(MyInputFloat);
            }
            else
            {
                bytes_per_blockelement = mfm_numdims * sizeof(MyOutputFloat);
            }
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        break;

    case IO_MFM_GRADIENTS_BX:
    case IO_MFM_GRADIENTS_BY:
    case IO_MFM_GRADIENTS_BZ:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC)
        if (mode)
        {
            bytes_per_blockelement = mfm_numdims * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = mfm_numdims * sizeof(MyOutputFloat);
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC)
        break;

    case IO_MFM_GRADIENTS_PHI:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
        if (mode)
        {
            bytes_per_blockelement = mfm_numdims * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = mfm_numdims * sizeof(MyOutputFloat);
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC) &&
       // defined(DIVBCLEANING_DEDNER)
        break;

    case IO_DUSTL:
#if defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        if (mode)
        {
            bytes_per_blockelement = LT_NMetP * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = LT_NMetP * sizeof(MyOutputFloat);
        }
#endif // defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        break;

    case IO_DUSTS:
#if defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        if (mode)
        {
            bytes_per_blockelement = LT_NMetP * sizeof(MyInputFloat);
        }
        else
        {
            bytes_per_blockelement = LT_NMetP * sizeof(MyOutputFloat);
        }
#endif // defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        break;

    case IO_LASTENTRY:
        ENDRUN("Last enrty in output list reached.");
        break;
    default:
        VERBOSE(1, "Warning in getting bytes per blockelement: case unknown (blocknr = %d)", blocknr);
    }

    return bytes_per_blockelement;
}

/**
 * @brief Determines the data type used in a specified block.
 *
 * This function returns an integer representing the data type of the elements within a block,
 * based on the block type provided. The function uses a switch statement to map each block type
 * to a specific data type identifier.
 *
 * @param[in] blocknr The block number (of type `enum iofields`) for which the data type is to be determined.
 *
 * @return An integer indicating the data type of the block elements:
 *         - 0 for `native int`
 *         - 1 for `native MyOutputFloat`
 *         - 2 for `native long long` (when `LONGIDS` is defined)
 */
int get_datatype_in_block(enum iofields blocknr)
{
    int typekey;

    switch (blocknr)
    {
    case IO_ID:
#ifdef LONGIDS
        typekey = 2; /* native long long */
#else // LONGIDS
        typekey = 0; /* native int */
#endif // LONGIDS
        break;

    case IO_TRUENGB:
    case IO_MAINHALO:
    case IO_BHPROGS:
        typekey = 0; /* native int */
        break;

    default:
        typekey = 1; /* native MyOutputFloat */
        break;
    }

    return typekey;
}

/**
 * @brief Determines the number of values per block element for a given block type.
 *
 * This function returns the number of values associated with each element in a specified block,
 * based on the block type provided. The function uses a switch statement to map each block type to
 * its corresponding number of values per element.
 *
 * @param[in] blocknr The block number (of type `enum iofields`) for which the number of values per
 *                    block element is to be determined.
 *
 * @return The number of values per block element for the given block type. Returns 0 if the block
 *         type is not recognized.
 */
int get_values_per_blockelement(enum iofields blocknr)
{
    int values = 0;

    switch (blocknr)
    {
    case IO_POS:
    case IO_VEL:
    case IO_ACCEL:
    case IO_BFLD:
    case IO_GRADU:
    case IO_GRADPSI:
    case IO_GRADPHI:
    case IO_DBDT:
    case IO_ROTB:
    case IO_SROTB:
    case IO_STRESSDIAG:
    case IO_STRESSOFFDIAG:
    case IO_VBULK:
    case IO_BH_Kin_ConeAxis:
    case IO_VORT:
    case IO_SHNORMAL:
    case IO_BHSPIN:
    case IO_DVEL:
        values = 3;
        break;

    case IO_ID:
    case IO_MASS:
    case IO_SECONDORDERMASS:
    case IO_U:
    case IO_RHO:
    case IO_NE:
    case IO_NH:
    case IO_HII:
    case IO_HeI:
    case IO_HeII:
    case IO_HeIII:
    case IO_H2I:
    case IO_H2II:
    case IO_HM:
    case IO_HD:
    case IO_DI:
    case IO_DII:
    case IO_HeHII:
    case IO_HSML:
    case IO_SFR:
    case IO_AGE:
    case IO_DELAYTIME:
    case IO_DECOUPLE_TIME_AGN:
    case IO_HSMS:
    case IO_ACRS:
    case IO_POT:
    case IO_PHIDOT:
    case IO_DTENTR:
    case IO_STRESSBULK:
    case IO_SHEARCOEFF:
    case IO_PRESSURE_ANISO:
    case IO_ENERGY_VISC:
    case IO_TSTP:
    case IO_VRMS:
    case IO_MAINHALO:
    case IO_TRUENGB:
    case IO_VTAN:
    case IO_VRAD:
    case IO_VDIV:
    case IO_VROT:
    case IO_GRADIENT_ORDER:
    case IO_DPP:
    case IO_DIVB:
    case IO_ABVC:
    case IO_ABVR:
    case IO_ABVH:
    case IO_ACVC:
    case IO_AMDC:
    case IO_PHI:
    case IO_XPHI:
    case IO_COOLRATE:
    case IO_CONDRATE:
    case IO_COOLTIME:
    case IO_DENN:
    case IO_BHMASS:
    case IO_ACRB:
    case IO_BHMDOT:
    case IO_BHPROGS:
    case IO_BHMBUB:
    case IO_BHMINI:
    case IO_BHMRAD:
    case IO_BHETADISK:
    case IO_MAXSIGNALVEL:
    case IO_MACH:
    case IO_SHSPEED:
    case IO_SHRHOUP:
    case IO_SHPRESUP:
    case IO_SHPRESDOWN:
    case IO_SHVELUP:
    case IO_SHVELDOWN:
    case IO_MACH_ALFVEN:
    case IO_SHALFVENUP:
    case IO_SHALFVENDOWN:
    case IO_SHOBLIQUITY:
    case IO_SHCOMPRESS:
    case IO_DMHSML:
    case IO_DMDENSITY:
    case IO_DMVELDISP:
    case IO_iMass:
    case IO_CLDX:
    case IO_HTEMP:
    case IO_TEMP:
    case IO_ZAGE:
    case IO_ZAGE_LLV:
    case IO_ZSMOOTH:
    case IO_CONTRIB:
    case IO_LMBCR_pCUT:
    case IO_LMBCR_eCUT:
    case IO_LMBCR_pPRESSURE:
    case IO_LMBCR_ePRESSURE:
    case IO_RHO_OLD:
    case IO_CRP_pmax:
    case IO_AGS_SOFT:
    case IO_AGS_DENS:
    case IO_AGS_ZETA:
    case IO_AGS_OMEGA:
    case IO_AGS_CORR:
    case IO_AGS_NGBS:
    case IO_WNGB:
    case IO_RHOSTAR:
    case IO_HSMLSTAR:
    case IO_NEIGHSTAR:
    case IO_DFRC:
    case IO_DRAG:
        values = 1;
        break;

    case IO_LMBCR_eSYNCHROTRON:
        values = 8;
        break;

    case IO_LMBCR_pNORM:
    case IO_LMBCR_pSLOPE:
#ifdef LMB_CR_PROTONS
        values = LMB_CR_PROTONS;
#endif // LMB_CR_PROTONS
        break;

    case IO_LMBCR_eSLOPE:
    case IO_LMBCR_eNORM:
#ifdef LMB_CR_ELECTRONS
        values = LMB_CR_ELECTRONS;
#endif // LMB_CR_ELECTRONS
        break;

    case IO_GRADIENT_DISTANCEMATRIX:
    case IO_GRADIENT_VELOCITYMATRIX:
        values = 9;
        break;

    case IO_Z:
#ifndef CS_MODEL
        values = 1;
#else
        values = 12;
#endif
        break;

    case IO_Zs:
#ifdef LT_STELLAREVOLUTION
        values = LT_NMetP;
#endif // LT_STELLAREVOLUTION
        break;

    case IO_ContribII:
    case IO_ContribIa:
    case IO_ContribAGB:
#ifdef LT_TRACK_CONTRIBUTES
        values = LT_NMetP;
#endif // LT_TRACK_CONTRIBUTES
        break;

    case IO_allZSMOOTH:
#ifdef LT_SMOOTH_ALLMETALS
        values = LT_NMetP;
#endif // LT_SMOOTH_ALLMETALS
        break;

    case IO_FB_M_H:
    case IO_FB_M_C:
    case IO_FB_E_H:
    case IO_FB_M_SF:
    case IO_FB_MF:
    case IO_FB_NMF:
    case IO_FB_EOUT:
    case IO_FB_CLOCK:
    case IO_FB_E_TOT_0:
    case IO_FB_TDYN:
    case IO_FB_EREC:
    case IO_FB_TSTARTMP:
#ifdef GM_MUPPI
        values = 1;
#endif
        break;

    case IO_FB_M_MO:
#ifdef MV_OUTPUT_MMOL
        values = 1;
#endif // MV_OUTPUT_MMOL
        break;

    case IO_FB_GRADRHO:
#if defined(GM_MUPPI) && defined(GM_GRADRHO_OUT)
        values = 3;
#endif // defined(GM_MUPPI) && defined(GM_GRADRHO_OUT)
        break;
    case IO_FB_EKINREC:
#ifdef GM_MUPPI
        values = 3;
#endif // GM_MUPPI
        break;

    case IO_DM_AVE_VEL:
    case IO_DM_AVE_SIG:
    case IO_DM_NPART:
#ifdef GM_DMVELS_OUTPUT
        values = 1;
#endif
        break;

    case IO_GRADENERGY:
#if defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
        values = 3;
#endif // defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
        break;

    case IO_GRADPRESSURE:
#ifdef AA_OUTPUT_GRADS
        values = 3;
#endif // AA_OUTPUT_GRADS
        break;

    case IO_MFM_GRADIENTS_VX:
    case IO_MFM_GRADIENTS_RHO:
    case IO_MFM_GRADIENTS_U:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        values = mfm_numdims;
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        break;

    case IO_MFM_GRADIENTS_VY:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        if constexpr (mfm_numdims > 1)
        {
            values = mfm_numdims;
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        break;

    case IO_MFM_GRADIENTS_VZ:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        if constexpr (mfm_numdims == 3)
        {
            values = mfm_numdims;
        }
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        break;

    case IO_MFM_GRADIENTS_BX:
    case IO_MFM_GRADIENTS_BY:
    case IO_MFM_GRADIENTS_BZ:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC)
        values = mfm_numdims;
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC)
        break;

    case IO_MFM_GRADIENTS_PHI:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
        values = mfm_numdims;
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS) && defined(MAGNETIC) &&
       // defined(DIVBCLEANING_DEDNER)
        break;

    case IO_DUSTL:
#if defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        values = LT_NMetP;
#endif // defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        break;
    case IO_DUSTS:
#if defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        values = LT_NMetP;
#endif // defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        break;

    case IO_LASTENTRY:
        ENDRUN("Last enrty in output list reached.");
        break;
    default:
        VERBOSE(1, "Warning in getting values per blockelement: case unknown (blocknr = %d)", blocknr);
    }
    return values;
}

/**
 * @brief Determines the number of particles in a given block and flags the particle types present.
 *
 * This function calculates the total number of particles in a specified block, using information from
 * the header structure. It also updates an array to indicate which particle types are present in the block.
 *
 * @param[in] blocknr The block number (of type `enum iofields`) for which the particle count is to be determined.
 * @param[out] typelist An array of unsigned integers where each index corresponds to a particle type.
 *                      The array will be updated to indicate the presence (1) or absence (0) of each type.
 *                      The array should have at least 6 elements to accommodate the different particle types.
 *
 * @return The total number of particles present in the specified block.
 */
unsigned int get_particles_in_block(enum iofields blocknr, unsigned int *typelist)
{
    unsigned int nngb;
    unsigned int nall = 0, nsel = 0;
    unsigned int ntot_withmasses = 0;
    unsigned int ngas = header.npart[0];
    unsigned int nstars = header.npart[4];

    for (int i = 0; i < 6; i++)
    {
        typelist[i] = 0;

        if (header.npart[i] > 0)
        {
            nall += header.npart[i];
            typelist[i] = 1;
        }

        if (All.MassTable[i] == 0)
        {
            ntot_withmasses += header.npart[i];
        }
    }

    switch (blocknr)
    {
    case IO_POS:
    case IO_VEL:
    case IO_ACCEL:
    case IO_TSTP:
    case IO_ID:
    case IO_POT:
    case IO_SECONDORDERMASS:
    case IO_AGS_SOFT:
    case IO_AGS_DENS:
    case IO_AGS_ZETA:
    case IO_AGS_OMEGA:
    case IO_AGS_CORR:
    case IO_AGS_NGBS:
    case IO_MAINHALO:
    case IO_DVEL:
        return nall;
        break;

    case IO_MASS:
        for (int i = 0; i < 6; i++)
        {
            typelist[i] = 0;
            if (All.MassTable[i] == 0 && header.npart[i] > 0)
            {
                typelist[i] = 1;
            }
        }
        return ntot_withmasses;
        break;

    case IO_PHIDOT:
    case IO_U:
    case IO_RHO:
    case IO_NE:
    case IO_NH:
    case IO_HII:
    case IO_HeI:
    case IO_HeII:
    case IO_HeIII:
    case IO_H2I:
    case IO_H2II:
    case IO_HM:
    case IO_HD:
    case IO_DI:
    case IO_DII:
    case IO_HeHII:
    case IO_HSML:
    case IO_DELAYTIME:
    case IO_DECOUPLE_TIME_AGN:
    case IO_SFR:
    case IO_DTENTR:
    case IO_STRESSDIAG:
    case IO_STRESSOFFDIAG:
    case IO_STRESSBULK:
    case IO_SHEARCOEFF:
    case IO_PRESSURE_ANISO:
    case IO_ENERGY_VISC:
    case IO_BFLD:
    case IO_GRADU:
    case IO_DBDT:
    case IO_VRMS:
    case IO_VBULK:
    case IO_VTAN:
    case IO_VRAD:
    case IO_VDIV:
    case IO_VROT:
    case IO_GRADIENT_ORDER:
    case IO_GRADIENT_DISTANCEMATRIX:
    case IO_GRADIENT_VELOCITYMATRIX:
    case IO_VORT:
    case IO_DPP:
    case IO_DIVB:
    case IO_ABVC:
    case IO_ABVR:
    case IO_ABVH:
    case IO_ACVC:
    case IO_AMDC:
    case IO_PHI:
    case IO_XPHI:
    case IO_GRADPHI:
    case IO_GRADPSI:
    case IO_ROTB:
    case IO_SROTB:
    case IO_COOLRATE:
    case IO_CONDRATE:
    case IO_COOLTIME:
    case IO_DENN:
    case IO_MAXSIGNALVEL:
    case IO_MACH:
    case IO_SHSPEED:
    case IO_SHRHOUP:
    case IO_SHPRESUP:
    case IO_SHPRESDOWN:
    case IO_SHVELUP:
    case IO_SHVELDOWN:
    case IO_MACH_ALFVEN:
    case IO_SHALFVENUP:
    case IO_SHALFVENDOWN:
    case IO_SHOBLIQUITY:
    case IO_SHCOMPRESS:
    case IO_SHNORMAL:
    case IO_CHEM:
    case IO_FB_M_H:
    case IO_FB_M_C:
    case IO_FB_M_MO:
    case IO_FB_E_H:
    case IO_FB_M_SF:
    case IO_FB_MF:
    case IO_FB_NMF:
    case IO_FB_EOUT:
    case IO_FB_CLOCK:
    case IO_FB_E_TOT_0:
    case IO_FB_TDYN:
    case IO_FB_EREC:
    case IO_FB_GRADRHO:
    case IO_FB_TCOOL:
    case IO_FB_EKINREC:
    case IO_DM_AVE_VEL:
    case IO_DM_AVE_SIG:
    case IO_DM_NPART:
    case IO_FB_TSTARTMP:
    case IO_LMBCR_pNORM:
    case IO_LMBCR_eNORM:
    case IO_LMBCR_pSLOPE:
    case IO_LMBCR_eSLOPE:
    case IO_LMBCR_pCUT:
    case IO_LMBCR_eCUT:
    case IO_LMBCR_pPRESSURE:
    case IO_LMBCR_ePRESSURE:
    case IO_LMBCR_eSYNCHROTRON:
    case IO_RHO_OLD:
    case IO_CRP_pmax:
    case IO_GRADENERGY:
    case IO_GRADPRESSURE:
    case IO_MFM_GRADIENTS_VX:
    case IO_MFM_GRADIENTS_VY:
    case IO_MFM_GRADIENTS_VZ:
    case IO_MFM_GRADIENTS_RHO:
    case IO_MFM_GRADIENTS_U:
    case IO_MFM_GRADIENTS_BX:
    case IO_MFM_GRADIENTS_BY:
    case IO_MFM_GRADIENTS_BZ:
    case IO_MFM_GRADIENTS_PHI:
    case IO_DFRC:
    case IO_DRAG:
        for (int i = 1; i < 6; i++)
        {
            typelist[i] = 0;
        }
        return ngas;
        break;

    case IO_AGE:
        for (int i = 0; i < 6; i++)
#ifdef BLACK_HOLES
            if (i != 4 && i != 5)
            {
                typelist[i] = 0;
            }
        return nstars + header.npart[5];
#else // BLACK_HOLES
            if (i != 4)
            {
                typelist[i] = 0;
            }
        return nstars;
#endif // BLACK_HOLES
        break;

    case IO_TRUENGB:
    case IO_WNGB:
        nngb = ngas;
        for (int i = 1; i < 4; i++)
        {
            typelist[i] = 0;
        }
#ifdef LT_STELLAREVOLUTION
        nngb += header.npart[4];
#else // LT_STELLAREVOLUTION
        typelist[4] = 0;
#endif // LT_STELLAREVOLUTION
#ifdef BLACK_HOLES
        nngb += header.npart[5];
#else // BLACK_HOLES
        typelist[5] = 0;
#endif // BLACK_HOLES
        return nngb;
        break;

    case IO_HSMS:
        for (int i = 0; i < 6; i++)
        {
            if (i != 4)
            {
                typelist[i] = 0;
            }
        }
        return nstars;
        break;

    case IO_ACRS:
        for (int i = 0; i < 6; i++)
        {
            if (i != 4)
            {
                typelist[i] = 0;
            }
        }
        return nstars;
        break;

    case IO_RHOSTAR:
    case IO_HSMLSTAR:
    case IO_NEIGHSTAR:
        for (int i = 0; i < 6; i++)
        {
            if (i != 4)
            {
                typelist[i] = 0;
            }
        }
        return nstars;
        break;

    case IO_Z:
        for (int i = 0; i < 6; i++)
        {
            if (i != 0 && i != 4)
            {
                typelist[i] = 0;
            }
        }
        return ngas + nstars;
        break;

    case IO_BHMASS:
    case IO_ACRB:
    case IO_BHMDOT:
    case IO_BHMBUB:
    case IO_BHMINI:
    case IO_BHMRAD:
    case IO_BHSPIN:
    case IO_BHETADISK:
    case IO_BHPROGS:
    case IO_BH_Kin_ConeAxis:
        for (int i = 0; i < 6; i++)
        {
            if (i != 5)
            {
                typelist[i] = 0;
            }
        }
        return header.npart[5];
        break;

    case IO_DMHSML:
    case IO_DMDENSITY:
    case IO_DMVELDISP:
        for (int i = 0; i < 6; i++)
        {
            if (((1 << i) & (FOF_PRIMARY_LINK_TYPES)))
            {
                nsel += header.npart[i];
            }
            else
            {
                typelist[i] = 0;
            }
        }
        return nsel;
        break;

    case IO_Zs:
    case IO_ContribII:
    case IO_ContribIa:
    case IO_ContribAGB:
        for (int i = 0; i < 6; i++)
        {
            if (i != 0 && i != 4)
            {
                typelist[i] = 0;
            }
        }
        return ngas + nstars;
        break;

    case IO_ZAGE:
    case IO_ZAGE_LLV:
        for (int i = 0; i < 6; i++)
        {
            if (i != 0 && i != 4)
            {
                typelist[i] = 0;
            }
        }
        return ngas + nstars;
        break;

    case IO_iMass:
        for (int i = 0; i < 6; i++)
        {
            if (i != 4)
            {
                typelist[i] = 0;
            }
        }
        return nstars;
        break;

    case IO_CLDX:
    case IO_HTEMP:
        for (int i = 0; i < 6; i++)
        {
            if (i != 0)
            {
                typelist[i] = 0;
            }
        }
        return ngas;
        break;

    case IO_TEMP:
        for (int i = 0; i < 6; i++)
        {
            if (i != 0)
            {
                typelist[i] = 0;
            }
        }
        return ngas;
        break;
    case IO_ZSMOOTH:
        for (int i = 0; i < 6; i++)
#ifndef LT_SMOOTHZ_IN_IMF_SWITCH
            if (i != 0)
#else // LT_SMOOTHZ_IN_IMF_SWITCH
            if (i != 0 && i != 4)
#endif // LT_SMOOTHZ_IN_IMF_SWITCH
                typelist[i] = 0;
#ifndef LT_SMOOTHZ_IN_IMF_SWITCH
        return ngas;
#else // LT_SMOOTHZ_IN_IMF_SWITCH
        return ngas + nstars;
#endif // LT_SMOOTHZ_IN_IMF_SWITCH
        break;

    case IO_allZSMOOTH:
        for (int i = 0; i < 6; i++)
#ifndef LT_SMOOTHZ_IN_IMF_SWITCH
            if (i != 0)
#else // LT_SMOOTHZ_IN_IMF_SWITCH
            if (i != 0 && i != 4)
#endif // LT_SMOOTHZ_IN_IMF_SWITCH
                typelist[i] = 0;
#ifndef LT_SMOOTHZ_IN_IMF_SWITCH
        return ngas;
#else // LT_SMOOTHZ_IN_IMF_SWITCH
        return ngas + nstars;
#endif // LT_SMOOTHZ_IN_IMF_SWITCH
        break;

    case IO_CONTRIB:
        for (int i = 0; i < 6; i++)
        {
            if (i != 0 && i != 4)
            {
                typelist[i] = 0;
            }
        }
        return ngas + nstars;
        break;

    case IO_DUSTL:
    case IO_DUSTS:
        for (int i = 0; i < 6; i++)
        {
            if (i != 0)
            {
                typelist[i] = 0;
            }
        }
        return ngas;
        break;

    case IO_LASTENTRY:
        ENDRUN("Last entry in get_particles_in_block");
        break;
    default:
        VERBOSE(1, "Warning in getting particles per block: case unknown (blocknr = %d)", blocknr);
    }

    ENDRUN("Trying to determine number of particles for nonexisting blocknumber");
    return 0;
}

/**
 * @brief Checks if a block is present in the output file.
 *
 * This function determines whether a specific block, identified by the `blocknr` parameter, is
 * present in the output file. It returns a boolean-like integer indicating the presence of the block.
 * The function currently assumes that blocks identified by certain `iofields` enum values are always
 * present.
 *
 * @param[in] blocknr The block number (of type `enum iofields`) to check for presence in the output file.
 *
 * @return An integer value indicating the presence of the block:
 *         - Returns 1 if the block is present.
 *         - Returns 0 if the block is not present.
 */
int blockpresent(enum iofields blocknr)
{
    switch (blocknr)
    {
    case IO_POS:
    case IO_VEL:
    case IO_ID:
    case IO_MASS:
    case IO_U:
    case IO_RHO:
    case IO_HSML:
        return 1; /* always present */

    case IO_NE:
    case IO_NH:
        if (All.CoolingOn == 0)
        {
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
            return 1;
#else //  defined (CHEMISTRY) || defined (UM_CHEMISTRY)
            return 0;
#endif //  defined (CHEMISTRY) || defined (UM_CHEMISTRY)
        }
        else
        {
            return 1;
        }

    case IO_HSMS:
#ifdef SUBFIND
        return 1;
#else // SUBFIND
        return 0;
#endif // SUBFIND

    case IO_ACRS:
#ifdef LT_STELLAREVOLUTION
        return 1;
#else // LT_STELLAREVOLUTION
        return 0;
#endif // LT_STELLAREVOLUTION

    case IO_SFR:
#ifdef SFR
        if (All.StarformationOn == 1)
        {
            return 1;
        }
#endif // SFR
        return 0;
    case IO_AGE:
#ifdef STELLARAGE
        if (All.StarformationOn == 1)
        {
            return 1;
        }
#endif // STELLARAGE
        return 0;
    case IO_Z:
#ifdef METALS
        if (All.StarformationOn == 1)
        {
            return 1;
        }
#endif // METALS
        return 0;

    case IO_DELAYTIME:
#ifdef WINDS
        return 1;
#else // WINDS
        return 0;
#endif // WINDS

    case IO_DECOUPLE_TIME_AGN:
#ifdef PB_BH_KIN_FEED_DECOUPLE_WIND
        return 1;
#else // PB_BH_KIN_FEED_DECOUPLE_WIND
        return 0;
#endif // PB_BH_KIN_FEED_DECOUPLE_WIND
        break;

    case IO_HeI:
    case IO_HeII:
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        return 1;
#else // defined (CHEMISTRY) || defined (UM_CHEMISTRY)
        return 0;
#endif // defined (CHEMISTRY) || defined (UM_CHEMISTRY)

    case IO_HII:
    case IO_HeIII:
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        return 1;
#else // defined (CHEMISTRY) || defined (UM_CHEMISTRY)
        return 0;
#endif // defined (CHEMISTRY) || defined (UM_CHEMISTRY)

    case IO_H2I:
    case IO_H2II:
    case IO_HM:
#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        return 1;
#else // defined (CHEMISTRY) || defined (UM_CHEMISTRY)
        return 0;
#endif // defined (CHEMISTRY) || defined (UM_CHEMISTRY)

    case IO_HD:
    case IO_DI:
    case IO_DII:
    case IO_HeHII:
#ifdef UM_CHEMISTRY
        return 1;
#else // UM_CHEMISTRY
        return 0;
#endif // UM_CHEMISTRY

    case IO_POT:
#if defined(OUTPUTPOTENTIAL) || defined(SUBFIND_RESHUFFLE_AND_POTENTIAL)
        return 1;
#else // defined(OUTPUTPOTENTIAL) || defined(SUBFIND_RESHUFFLE_AND_POTENTIAL)
        return 0;
#endif // defined(OUTPUTPOTENTIAL) || defined(SUBFIND_RESHUFFLE_AND_POTENTIAL)

    case IO_PHIDOT:
#ifdef PHIDOT
        return 1;
#else // PHIDOT
        return 0;
#endif // PHIDOT

    case IO_ACCEL:
#ifdef OUTPUTACCELERATION
        return 1;
#else // OUTPUTACCELERATION
        return 0;
#endif // OUTPUTACCELERATION

    case IO_DTENTR:
#ifdef OUTPUTCHANGEOFENTROPY
        return 1;
#else // OUTPUTCHANGEOFENTROPY
        return 0;
#endif // OUTPUTCHANGEOFENTROPY

    case IO_STRESSDIAG:
#ifdef OUTPUTSTRESS
        return 1;
#else // OUTPUTSTRESS
        return 0;
#endif // OUTPUTSTRESS

    case IO_STRESSOFFDIAG:
#ifdef OUTPUTSTRESS
        return 1;
#else // OUTPUTSTRESS
        return 0;
#endif // OUTPUTSTRESS

    case IO_STRESSBULK:
#ifdef OUTPUTBULKSTRESS
        return 1;
#else // OUTPUTBULKSTRESS
        return 0;
#endif // OUTPUTBULKSTRESS

    case IO_SHEARCOEFF:
#ifdef OUTPUTSHEARCOEFF
        return 1;
#else // OUTPUTSHEARCOEFF
        return 0;
#endif // OUTPUTSHEARCOEFF

    case IO_PRESSURE_ANISO:
#ifdef OUTPUT_PRESSURE_ANISO
        return 1;
#else // OUTPUT_PRESSIRE_ANISO
        return 0;
#endif // OUTPUT_PRESSURE_ANISO

    case IO_ENERGY_VISC:
#ifdef OUTPUT_ENERGY_VISC
        return 1;
#else // OUTPUT_ENERGY_VISC
        return 0;
#endif // OUTPUT_ENERGY_VISC

    case IO_TSTP:
#ifdef OUTPUTTIMESTEP
        return 1;
#else // OUTPUTTIMESTEP
        return 0;
#endif // OUTPUTTIMESTEP

    case IO_BFLD:
#ifdef MAGNETIC
        return 1;
#else // MAGNETIC
        return 0;
#endif // MAGNETIC

    case IO_GRADU:
#ifdef TIME_DEP_ART_COND
        return 1;
#else // TIME_DEP_ART_COND
        return 0;
#endif // TIME_DEP_ART_COND

    case IO_DBDT:
#ifdef DBOUTPUT
        return 1;
#else // DBOUTPUT
        return 0;
#endif // DBOUTPUT

    case IO_VRMS:
    case IO_VBULK:
#ifdef JD_VTURB
        return 1;
#else // JD_VTURB
        return 0;
#endif // JD_VTURB

    case IO_TRUENGB:
    case IO_WNGB:
#ifdef KD_OUTPUT_NGBS
        return 1;
#else // KD_OUTPUT_NGBS
        return 0;
#endif // KD_OUTPUT_NGBS

    case IO_MAINHALO:
#if defined(KD_MAIN_HALO) && defined(SUBFIND)
        return 1;
#else // KD_MAIN_HALO && SUBFIND
        return 0;
#endif // KD_MAIN_HALO && SUBFIND

    case IO_VRAD:
    case IO_VTAN:
#ifdef JD_DECOMPOSE_VTURB
        return 1;
#else // JD_DECOMPOSE_VTURB
        return 0;
#endif // JD_DECOMPOSE_VTURB

    case IO_VDIV:
    case IO_VROT:
#ifdef OUTPUT_DIV_CURL
        return 1;
#else // OUTPUT_DIV_CURL
        return 0;
#endif // OUTPUT_DIV_CURL

    case IO_VORT:
#ifdef OUTPUT_VORTICITY
        return 1;
#else // OUTPUT_VORTICITY
        return 0;
#endif // OUTPUT_VORTICITY

    case IO_GRADIENT_ORDER:
#if defined(OUTPUT_GRADIENT_ORDER)
        return 1;
#else // OUTPUT_GRADIENT_ORDER
        return 0;
#endif // OUTPUT_GRADIENT_ORDER

    case IO_GRADIENT_DISTANCEMATRIX:
    case IO_GRADIENT_VELOCITYMATRIX:
#ifdef OUTPUT_GRADIENT_MATRICES
        return 1;
#else // OUTPUT_GRADIENT_MATRICES
        return 0;
#endif // OUTPUT_GRADIENT_MATRICES

    case IO_DPP:
#if (defined(JD_DPP) || defined(LMB_DPP))
        return 1;
#else // (defined(JD_DPP) || defined(LMB_DPP))
        return 0;
#endif // (defined(JD_DPP) || defined(LMB_DPP))

    case IO_DIVB:
#ifdef MAGNETIC
        return 1;
#else // MAGNETIC
        return 0;
#endif // MAGNETIC

    case IO_ABVC:
#ifdef OUTPUT_ART_VISC
        return 1;
#else // OUTPUT_ART_VISC
        return 0;
#endif // OUTPUT_ART_VISC

    case IO_ABVR:
#if (TIME_DEP_ART_VISC > 0) && defined(ART_VISC_DEBUG)
        return 1;
#else // (TIME_DEP_ART_VISC > 0) && defined(ART_VISC_DEBUG)
        return 0;
#endif // (TIME_DEP_ART_VISC > 0) && defined(ART_VISC_DEBUG)

    case IO_ABVH:
#if (TIME_DEP_ART_VISC > 0) && defined(ART_VISC_DEBUG)
        return 1;
#else // TIME_DEP_ART_VISC && defined(ART_VISC_DEBUG)
        return 0;
#endif // TIME_DEP_ART_VISC && defined(ART_VISC_DEBUG)

    case IO_ACVC:
#ifdef TIME_DEP_ART_COND
        return 1;
#else // TIME_DEP_ART_COND
        return 0;
#endif // TIME_DEP_ART_COND

    case IO_AMDC:
#ifdef TIME_DEP_MAGN_DISP
        return 1;
#else // TIME_DEP_MAGN_DISP
        return 0;
#endif // TIME_DEP_MAGN_DISP

    case IO_PHI:
#if defined(OUTPUTDEDNER) || defined(DIVBCLEANING_TRICCO)
        return 1;
#else // OUTPUTDEDNER
        return 0;
#endif // OUTPUTDEDNER

    case IO_XPHI:
#if defined(MAGNETIC) && defined(SFR)
        return 1;
#else // defined(MAGNETIC) && defined(SFR)
        return 0;
#endif // defined(MAGNETIC) && defined(SFR)

    case IO_GRADPSI:
#ifdef DIVBCLEANING_TRICCO
        return 1;
#else
        return 0;
#endif

    case IO_GRADPHI:
#ifdef OUTPUTDEDNER
        return 1;
#else // OUTPUTDEDNER
        return 0;
#endif // OUTPUTDEDNER

    case IO_ROTB:
#ifdef OUTPUT_ROTB
        return 1;
#else // OUTPUT_ROTB
        return 0;
#endif // OUTPUT_ROTB

    case IO_SROTB:
#ifdef OUTPUT_SROTB
        return 1;
#else // OUTPUT_SROTB
        return 0;
#endif // OUTPUT_SROTB

    case IO_COOLRATE:
#ifdef OUTPUTCOOLRATE
        return 1;
#else // OUTPUTCOOLRATE
        return 0;
#endif // OUTPUTCOOLRATE

    case IO_CONDRATE:
#ifdef OUTPUTCONDRATE
        return 1;
#else // OUTPUTCONDRATE
        return 0;
#endif // OUTPUTCONDRATE

    case IO_COOLTIME:
#ifdef OUTPUTCOOLTIME
        return 1;
#else // OUTPUTCOOLTIME
        return 0;
#endif // OUTPUTCOOLTIME

    case IO_DENN:
#ifdef OUTPUTDENSNORM
        return 1;
#else // OUTPUTDENSNORM
        return 0;
#endif // OUTPUTDENSNORM

    case IO_ACRB:
    case IO_BHMASS:
    case IO_BHMDOT:
#ifdef BLACK_HOLES
        return 1;
#else // BLACK_HOLES
        return 0;
#endif // BLACK_HOLES

    case IO_BH_Kin_ConeAxis:
#if (defined(BLACK_HOLES) && defined(PB_BH_KIN_EJECT_PART_INSIDE_CONE))
        return 1;
#else // BLACK_HOLES && PB_BH_KIN_EJECT_PART_INSIDE_CONE
        return 0;
#endif // BLACK_HOLES && PB_BH_KIN_EJECT_PART_INSIDE_CONE
        break;

    case IO_BHPROGS:
#ifdef BLACK_HOLES
        return 1;
#else // BLACK_HOLES
        return 0;
#endif // BLACK_HOLES

    case IO_BHMRAD:
        return 0;

    case IO_BHSPIN:
#ifdef LS_BLACK_HOLES_SPIN_EVOLUTION
        return 1;
#else // LS_BLACK_HOLES_SPIN_EVOLUTION
        return 0;
#endif // LS_BLACK_HOLES_SPIN_EVOLUTION

    case IO_BHETADISK:
#ifdef LS_BLACK_HOLES_SPIN_EVOLUTION
        return 1;
#else // LS_BLACK_HOLES_SPIN_EVOLUTION
        return 0;
#endif // LS_BLACK_HOLES_SPIN_EVOLUTION

    case IO_MAXSIGNALVEL:
#ifdef OUTPUTMAXSIGVEL
        return 1;
#else // OUTPUTMAXSIGVEL
        return 0;
#endif // OUTPUTMAXSIGVEL

    case IO_MACH:
#ifdef SHOCKFINDER
        return 1;
#else // SHOCKFINDER
        return 0;
#endif // SHOCKFINDER

    case IO_MACH_ALFVEN:
#if defined(SHOCKFINDER) && defined(MAGNETIC)
        return 1;
#else // defined(SHOCKFINDER) && defined(SHOCKFINDER_MAGNETIC)
        return 0;
#endif // defined(SHOCKFINDER) && defined(SHOCKFINDER_MAGNETIC)

    case IO_SHSPEED:
    case IO_SHCOMPRESS:
    case IO_SHNORMAL:
#ifdef SHOCKFINDER
        return 1;
#else // SHOCKFINDER
        return 0;
#endif // SHOCKFINDER

    case IO_SHRHOUP:
    case IO_SHPRESUP:
    case IO_SHPRESDOWN:
    case IO_SHVELUP:
    case IO_SHVELDOWN:
#if defined(SHOCKFINDER) && defined(SHOCKFINDER_RECONSTRUCT)
        return 1;
#else // defined(SHOCKFINDER) && defined(SHOCKFINDER_RECONSTRUCT)
        return 0;
#endif // defined(SHOCKFINDER) && defined(SHOCKFINDER_RECONSTRUCT)

    case IO_SHALFVENUP:
#if defined(SHOCKFINDER) && defined(SHOCKFINDER_RECONSTRUCT) && defined(MAGNETIC)
        return 1;
#else //  defined(SHOCKFINDER) && defined(SHOCKFINDER_RECONSTRUCT) && defined(MAGNETIC)
        return 0;
#endif //  defined(SHOCKFINDER) && defined(SHOCKFINDER_RECONSTRUCT) && defined(MAGNETIC)

    case IO_SHALFVENDOWN:
#if defined(SHOCKFINDER) && defined(SHOCKFINDER_RECONSTRUCT) && defined(MAGNETIC) && defined(LMB_NLDSA_SLOPE)
        return 1;
#else //  defined(SHOCKFINDER) && defined(SHOCKFINDER_RECONSTRUCT) && defined(MAGNETIC) && defined(LMB_NLDSA_SLOPE)
        return 0;
#endif //  defined(SHOCKFINDER) && defined(SHOCKFINDER_RECONSTRUCT) && defined(MAGNETIC) && defined(LMB_NLDSA_SLOPE)

    case IO_SHOBLIQUITY:
#if defined(SHOCKFINDER) && defined(MAGNETIC)
        return 1;
#else // defined(SHOCKFINDER) && defined(MAGNETIC)
        return 0;
#endif // defined(SHOCKFINDER) && defined(MAGNETIC)

    case IO_LMBCR_pNORM:
    case IO_LMBCR_pSLOPE:
    case IO_LMBCR_pCUT:
#ifdef LMB_CR_PROTONS
        return 1;
#else // LMB_CR_PROTONS
        return 0;
#endif // LMB_CR_PROTONS

    case IO_LMBCR_eNORM:
    case IO_LMBCR_eSLOPE:
    case IO_LMBCR_eCUT:
#ifdef LMB_CR_ELECTRONS
        return 1;
#else // LMB_CR_ELECTRONS
        return 0;
#endif // LMB_CR_ELECTRONS

    case IO_LMBCR_pPRESSURE:
    case IO_LMBCR_ePRESSURE:
#ifdef LMB_SPECTRAL_CRs
        return 1;
#else // LMB_SPECTRAL_CRs
        return 0;
#endif // LMB_SPECTRAL_CRs

    case IO_CRP_pmax:
#if defined(LMB_CR_PROTONS) && defined(LMB_CRs_CALCULATE_P_MAX)
        return 1;
#else // defined(LMB_CR_PROTONS) && defined(LMB_CR_PMAX)
        return 0;
#endif // defined(LMB_CR_PROTONS) && defined(LMB_CR_PMAX)

    case IO_RHO_OLD:
#ifdef READ_RHO_OLD
        return 1;
#else // READ_RHO_OLD
        return 0;
#endif // READ_RHO_OLD

    case IO_LMBCR_eSYNCHROTRON:
#ifdef LMB_CR_OUTPUT_SYNCHROTRON
        return 1;
#else // LMB_CR_OUTPUT_SYNCHROTRON
        return 0;
#endif // LMB_CR_OUTPUT_SYNCHROTRON

    case IO_SECONDORDERMASS:
        if (header.flag_ic_info == FLAG_SECOND_ORDER_ICS)
        {
            return 1;
        }
        else
        {
            return 0;
        }

    case IO_DMHSML:
    case IO_DMDENSITY:
    case IO_DMVELDISP:
#if defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        return 1;
#else // defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        return 0;
#endif // defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)

    case IO_Zs:
    case IO_iMass:
#ifdef LT_STELLAREVOLUTION
        return 1;
#else // LT_STELLAREVOLUTION
        return 0;
#endif // LT_STELLAREVOLUTION

    case IO_ContribII:
    case IO_ContribIa:
    case IO_ContribAGB:
#ifdef LT_TRACK_CONTRIBUTES
        return 1;
#else // LT_TRACK_CONTRIBUTES
        return 0;
#endif // LT_TRACK_CONTRIBUTES

    case IO_CLDX:
#if defined(LT_STELLAREVOLUTION) && !defined(GM_MUPPI)
        return 1;
#else // defined(LT_STELLAREVOLUTION) && !defined(GM_MUPPI)
        return 0;
#endif // defined(LT_STELLAREVOLUTION) && !defined(GM_MUPPI)

    case IO_HTEMP:
#if defined(LT_STELLAREVOLUTION) && !defined(GM_MUPPI)
        return 1;
#else // defined(LT_STELLAREVOLUTION) && !defined(GM_MUPPI)
        return 0;
#endif // defined(LT_STELLAREVOLUTION) && !defined(GM_MUPPI)

    case IO_TEMP:
#ifdef COOLING
        return 1;
#else // COOLING
        return 0;
#endif // COOLING

    case IO_ZAGE:
#ifdef LT_ZAGE
        return 1;
#else // LT_ZAGE
        return 0;
#endif // LT_ZAGE

    case IO_ZAGE_LLV:
#ifdef LT_ZAGE_LLV
        return 1;
#else // LT_ZAGE_LLV
        return 0;
#endif // LT_ZAGE_LLV

    case IO_CONTRIB:
#ifdef LT_TRACK_CONTRIBUTES
        return 1;
#else // LT_TRACK_CONTRIBUTES
        return 0;
#endif // LT_TRACK_CONTRIBUTES

    case IO_ZSMOOTH:
#if defined(LT_SMOOTH_Z) && !defined(LT_SMOOTH_ALLMETALS)
        return 1;
#else // defined(LT_SMOOTH_Z) && !defined(LT_SMOOTH_ALLMETALS)
        return 0;
#endif // defined(LT_SMOOTH_Z) && !defined(LT_SMOOTH_ALLMETALS)

    case IO_allZSMOOTH:
#ifdef LT_SMOOTH_ALLMETALS
        return 1;
#else // LT_SMOOTH_ALLMETALS
        return 0;
#endif // LT_SMOOTH_ALLMETALS

    case IO_FB_M_H:
    case IO_FB_M_C:
    case IO_FB_E_H:
    case IO_FB_M_SF:
    case IO_FB_MF:
    case IO_FB_NMF:
    case IO_FB_EOUT:
    case IO_FB_CLOCK:
    case IO_FB_E_TOT_0:
    case IO_FB_TDYN:
    case IO_FB_EREC:
    case IO_FB_EKINREC:
    case IO_FB_TSTARTMP:
#ifdef GM_MUPPI
        return 1;
#else // GM_MUPPI
        return 0;
#endif // GM_MUPPI

    case IO_FB_M_MO:
#ifdef MV_OUTPUT_MMOL
        return 1;
#else // MV_OUTPUT_MMOL
        return 0;
#endif // MV_OUTPUT_MMOL

    case IO_FB_GRADRHO:
#if defined(GM_MUPPI) && defined(GM_GRADRHO_OUT)
        return 1;
#else // defined(GM_MUPPI) && defined(GM_GRADRHO_OUT)
        return 0;
#endif // defined(GM_MUPPI) && defined(GM_GRADRHO_OUT)

    case IO_DM_AVE_VEL:
    case IO_DM_AVE_SIG:
    case IO_DM_NPART:
#ifdef GM_DMVELS_OUTPUT
        return 1;
#else
        return 0;
#endif
        break;
    case IO_AGS_SOFT:
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTGRAVSOFT)
        return 1;
#else // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTGRAVSOFT)
        return 0;
#endif // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTGRAVSOFT)

    case IO_AGS_DENS:
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTGRAVNUMDENS)
        return 1;
#else // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTGRAVNUMDENS)
        return 0;
#endif // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTGRAVNUMDENS)

    case IO_AGS_ZETA:
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTZETA)
        return 1;
#else //  defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTZETA)
        return 0;
#endif //  defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTZETA)

    case IO_AGS_OMEGA:
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTOMEGA)
        return 1;
#else // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTOMEGA)
        return 0;
#endif // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTOMEGA)

    case IO_AGS_CORR:
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTCORR)
        return 1;
#else //  defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTCORR)
        return 0;
#endif //  defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTCORR)

    case IO_AGS_NGBS:
#if defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTNGBS)
        return 1;
#else // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTNGBS)
        return 0;
#endif // defined(ADAPTGRAVSOFT) && defined(AGS_OUTPUTNGBS)

    case IO_GRADENERGY:
#if defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
        return 1;
#else // defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
        return 0;
#endif // defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)

    case IO_GRADPRESSURE:
#ifdef AA_OUTPUT_GRADS
        return 1;
#else // AA_OUTPUT_GRADS
        return 0;
#endif // AA_OUTPUT_GRADS

    case IO_MFM_GRADIENTS_VX:
    case IO_MFM_GRADIENTS_RHO:
    case IO_MFM_GRADIENTS_U:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        return 1;
#else // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        return 0;
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)

    case IO_MFM_GRADIENTS_VY:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        if constexpr (mfm_numdims > 1)
        {
            return 1;
        }
        else
        {
            return 0;
        }
#else // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        return 0;
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)

    case IO_MFM_GRADIENTS_VZ:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        if constexpr (mfm_numdims == 3)
        {
            return 1;
        }
        else
        {
            return 0;
        }
#else // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)
        return 0;
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MFM_OUTPUT_GRADIENTS)

    case IO_MFM_GRADIENTS_BX:
    case IO_MFM_GRADIENTS_BY:
    case IO_MFM_GRADIENTS_BZ:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MAGNETIC) && defined(MFM_OUTPUT_GRADIENTS)
        return 1;
#else // (GADGET_HYDRO == HYDRO_MFM) && defined(MAGNETIC) && defined(MFM_OUTPUT_GRADIENTS)
        return 0;
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MAGNETIC) && defined(MFM_OUTPUT_GRADIENTS)

    case IO_MFM_GRADIENTS_PHI:
#if (GADGET_HYDRO == HYDRO_MFM) && defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER) && defined(MFM_OUTPUT_GRADIENTS)
        return 1;
#else // (GADGET_HYDRO == HYDRO_MFM) && defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER) &&
      // defined(MFM_OUTPUT_GRADIENTS)
        return 0;
#endif // (GADGET_HYDRO == HYDRO_MFM) && defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER) &&
       // defined(MFM_OUTPUT_GRADIENTS)

    case IO_HSMLSTAR:
#if defined(GM_STARDENSITY) && !defined(GM_STARDENSITY_FIXAPERTURE)
        return 1;
#else // defined(GM_STARDENSITY) && !defined(GM_STARDENSITY_FIXAPERTURE)
        return 0;
#endif // defined(GM_STARDENSITY) && !defined(GM_STARDENSITY_FIXAPERTURE)

    case IO_NEIGHSTAR:
#if defined(GM_STARDENSITY) && defined(GM_STARDENSITY_FIXAPERTURE)
        return 1;
#else // defined(GM_STARDENSITY) && defined(GM_STARDENSITY_FIXAPERTURE)
        return 0;
#endif // defined(GM_STARDENSITY) && defined(GM_STARDENSITY_FIXAPERTURE)

    case IO_RHOSTAR:
#ifdef GM_STARDENSITY
        return 1;
#else // GM_STARDENSITY
        return 0;
#endif // GM_STARDENSITY

    case IO_DUSTL:
    case IO_DUSTS:
#ifdef GL_CR_DUST
        return 1;
#else // GL_CR_DUST
        return 0;
#endif // GL_CR_DUST

    case IO_DFRC:
    case IO_DVEL:
    case IO_DRAG:
#ifdef GT_DUST
        return 1;
#else // GT_DUST
        return 0;
#endif // GT_DUST

    case IO_BHMBUB:
    case IO_BHMINI:
    case IO_FB_TCOOL:
    case IO_CHEM:

    case IO_LASTENTRY:
        return 0; /* will not occur */
    default:
        VERBOSE(10, "Warning in checking if block is present: case unknown (blocknr = %d)", blocknr);
    }

    return 0; /* default: not present */
}

/**
 * @brief Associates a short 4-character block name with each block number.
 *
 * This function maps a given block number (of type `enum iofields`) to a 4-character label,
 * which is then stored in the provided `label` buffer. The labels are specific to the snapshot
 * `FileFormat=2` and are used to identify different blocks in the file.
 *
 * @param[in] blocknr The block number (of type `enum iofields`) for which the label is to be obtained.
 * @param[out] label A pointer to a character array where the 4-character block label will be copied.
 *                    The array should be large enough to hold at least 4 characters plus a null terminator.
 */
void get_Tab_IO_Label(enum iofields blocknr, char *label)
{
    switch (blocknr)
    {
    case IO_POS:
        memcpy(label, "POS ", 4);
        break;
    case IO_VEL:
        memcpy(label, "VEL ", 4);
        break;
    case IO_ID:
        memcpy(label, "ID  ", 4);
        break;
    case IO_MASS:
        memcpy(label, "MASS", 4);
        break;
    case IO_U:
        memcpy(label, "U   ", 4);
        break;
    case IO_RHO:
        memcpy(label, "RHO ", 4);
        break;
    case IO_NE:
        memcpy(label, "NE  ", 4);
        break;
    case IO_NH:
        memcpy(label, "NH  ", 4);
        break;
    case IO_HII:
        memcpy(label, "HII ", 4);
        break;
    case IO_HeI:
        memcpy(label, "HeI ", 4);
        break;
    case IO_HeII:
        memcpy(label, "HeII", 4);
        break;
    case IO_HeIII:
        memcpy(label, "He3 ", 4);
        break;
    case IO_H2I:
        memcpy(label, "H2I ", 4);
        break;
    case IO_H2II:
        memcpy(label, "H2II", 4);
        break;
    case IO_HM:
        memcpy(label, "HM  ", 4);
        break;
    case IO_HD:
        memcpy(label, "HD  ", 4);
        break;
    case IO_DI:
        memcpy(label, "DI  ", 4);
        break;
    case IO_DII:
        memcpy(label, "DII ", 4);
        break;
    case IO_HeHII:
        memcpy(label, "HeHp", 4);
        break;
    case IO_HSML:
        memcpy(label, "HSML", 4);
        break;
    case IO_SFR:
        memcpy(label, "SFR ", 4);
        break;
    case IO_AGE:
        memcpy(label, "AGE ", 4);
        break;
    case IO_DELAYTIME:
        memcpy(label, "DETI", 4);
        break;
    case IO_DECOUPLE_TIME_AGN:
        memcpy(label, "DTBH", 4);
        break;
    case IO_HSMS:
        memcpy(label, "HSMS", 4);
        break;
    case IO_ACRS:
        memcpy(label, "ACRS", 4);
        break;
    case IO_Z:
        memcpy(label, "Z   ", 4);
        break;
    case IO_POT:
        memcpy(label, "POT ", 4);
        break;
    case IO_PHIDOT:
        memcpy(label, "PHID", 4);
        break;
    case IO_ACCEL:
        memcpy(label, "ACCE", 4);
        break;
    case IO_DTENTR:
        memcpy(label, "ENDT", 4);
        break;
    case IO_STRESSDIAG:
        memcpy(label, "STRD", 4);
        break;
    case IO_STRESSOFFDIAG:
        memcpy(label, "STRO", 4);
        break;
    case IO_STRESSBULK:
        memcpy(label, "STRB", 4);
        break;
    case IO_SHEARCOEFF:
        memcpy(label, "SHCO", 4);
        break;
    case IO_PRESSURE_ANISO:
        memcpy(label, "PANI", 4);
        break;
    case IO_ENERGY_VISC:
        memcpy(label, "VISE", 4);
        break;
    case IO_TSTP:
        memcpy(label, "TSTP", 4);
        break;
    case IO_BFLD:
        memcpy(label, "BFLD", 4);
        break;
    case IO_GRADU:
        memcpy(label, "GRDU", 4);
        break;
    case IO_DBDT:
        memcpy(label, "DBDT", 4);
        break;
    case IO_VBULK:
        memcpy(label, "VBLK", 4);
        break;
    case IO_VRMS:
        memcpy(label, "VRMS", 4);
        break;
    case IO_VTAN:
        memcpy(label, "VTAN", 4);
        break;
    case IO_VRAD:
        memcpy(label, "VRAD", 4);
        break;
    case IO_MAINHALO:
        memcpy(label, "MHIX", 4);
        break;
    case IO_TRUENGB:
        memcpy(label, "TNGB", 4);
        break;
    case IO_WNGB:
        memcpy(label, "NGB ", 4);
        break;
    case IO_DPP:
        memcpy(label, "DPP ", 4);
        break;
    case IO_VDIV:
        memcpy(label, "VDIV", 4);
        break;
    case IO_VROT:
        memcpy(label, "VROT", 4);
        break;
    case IO_VORT:
        memcpy(label, "VORT", 4);
        break;
    case IO_GRADIENT_ORDER:
        memcpy(label, "GORD", 4);
        break;
    case IO_GRADIENT_DISTANCEMATRIX:
        memcpy(label, "GRDX", 4);
        break;
    case IO_GRADIENT_VELOCITYMATRIX:
        memcpy(label, "GRDV", 4);
        break;
    case IO_DIVB:
        memcpy(label, "DIVB", 4);
        break;
    case IO_ABVC:
        memcpy(label, "ABVC", 4);
        break;
    case IO_ABVR:
        memcpy(label, "ABVR", 4);
        break;
    case IO_ABVH:
        memcpy(label, "ABVH", 4);
        break;
    case IO_ACVC:
        memcpy(label, "ACVC", 4);
        break;
    case IO_AMDC:
        memcpy(label, "AMDC", 4);
        break;
    case IO_PHI:
        memcpy(label, "PHI ", 4);
        break;
    case IO_XPHI:
        memcpy(label, "XPHI", 4);
        break;
    case IO_GRADPSI:
        memcpy(label, "GPSI", 4);
        break;
    case IO_GRADPHI:
        memcpy(label, "GPHI", 4);
        break;
    case IO_ROTB:
        memcpy(label, "ROTB", 4);
        break;
    case IO_SROTB:
        memcpy(label, "SRTB", 4);
        break;
    case IO_COOLRATE:
        memcpy(label, "COOR", 4);
        break;
    case IO_CONDRATE:
        memcpy(label, "CONR", 4);
        break;
    case IO_COOLTIME:
        memcpy(label, "COOT", 4);
        break;
    case IO_DENN:
        memcpy(label, "DENN", 4);
        break;
    case IO_BHMASS:
        memcpy(label, "BHMA", 4);
        break;
    case IO_ACRB:
        memcpy(label, "ACRB", 4);
        break;
    case IO_BHMDOT:
        memcpy(label, "BHMD", 4);
        break;
    case IO_BH_Kin_ConeAxis:
        memcpy(label, "BHWI", 4);
        break;
    case IO_BHPROGS:
        memcpy(label, "BHPC", 4);
        break;
    case IO_BHMBUB:
        memcpy(label, "BHMB", 4);
        break;
    case IO_BHMINI:
        memcpy(label, "BHMI", 4);
        break;
    case IO_BHMRAD:
        memcpy(label, "BHMR", 4);
        break;
    case IO_BHSPIN:
        memcpy(label, "BHSP", 4);
        break;
    case IO_BHETADISK:
        memcpy(label, "BHED", 4);
        break;
    case IO_MAXSIGNALVEL:
        memcpy(label, "VSIG", 4);
        break;
    case IO_MACH:
        memcpy(label, "MACH", 4);
        break;
    case IO_SHSPEED:
        memcpy(label, "SHSP", 4);
        break;
    case IO_SHRHOUP:
        memcpy(label, "SHRH", 4);
        break;
    case IO_SHPRESUP:
        memcpy(label, "SHPU", 4);
        break;
    case IO_SHPRESDOWN:
        memcpy(label, "SHPD", 4);
        break;
    case IO_SHVELUP:
        memcpy(label, "SHVU", 4);
        break;
    case IO_SHVELDOWN:
        memcpy(label, "SHVD", 4);
        break;
    case IO_MACH_ALFVEN:
        memcpy(label, "MALF", 4);
        break;
    case IO_SHALFVENUP:
        memcpy(label, "SHAU", 4);
        break;
    case IO_SHALFVENDOWN:
        memcpy(label, "SHAD", 4);
        break;
    case IO_SHOBLIQUITY:
        memcpy(label, "SHOB", 4);
        break;
    case IO_SHCOMPRESS:
        memcpy(label, "SHCP", 4);
        break;
    case IO_SHNORMAL:
        memcpy(label, "SHNR", 4);
        break;
    case IO_SECONDORDERMASS:
        memcpy(label, "SOMA", 4);
        break;
    case IO_DMHSML:
        memcpy(label, "DMHS", 4);
        break;
    case IO_DMDENSITY:
        memcpy(label, "DMDE", 4);
        break;
    case IO_DMVELDISP:
        memcpy(label, "DMVD", 4);
        break;
    case IO_Zs:
        memcpy(label, "Zs  ", 4);
        break;
    case IO_ContribII:
        memcpy(label, "CII ", 4);
        break;
    case IO_ContribIa:
        memcpy(label, "CIa ", 4);
        break;
    case IO_ContribAGB:
        memcpy(label, "CAGB", 4);
        break;
    case IO_ZAGE:
        memcpy(label, "ZAge", 4);
        break;
    case IO_ZAGE_LLV:
        memcpy(label, "ZAlv", 4);
        break;
    case IO_iMass:
        memcpy(label, "iM  ", 4);
        break;
    case IO_CLDX:
        memcpy(label, "CLDX", 4);
        break;
    case IO_HTEMP:
        memcpy(label, "HOTT", 4);
        break;
    case IO_TEMP:
        memcpy(label, "TEMP", 4);
        break;
    case IO_CONTRIB:
        memcpy(label, "TRCK", 4);
        break;
    case IO_ZSMOOTH:
        memcpy(label, "ZsMT", 4);
        break;
    case IO_allZSMOOTH:
        memcpy(label, "ZSMT", 4);
        break;
    case IO_FB_M_H:
        memcpy(label, "MHOT", 4);
        break;
    case IO_FB_M_C:
        memcpy(label, "MCLD", 4);
        break;
    case IO_FB_M_MO:
        memcpy(label, "MMOL", 4);
        break;
    case IO_FB_E_H:
        memcpy(label, "EHOT", 4);
        break;
    case IO_FB_M_SF:
        memcpy(label, "MSF ", 4);
        break;
    case IO_FB_MF:
        memcpy(label, "MFST", 4);
        break;
    case IO_FB_NMF:
        memcpy(label, "NMF ", 4);
        break;
    case IO_FB_EOUT:
        memcpy(label, "EOUT", 4);
        break;
    case IO_FB_CLOCK:
        memcpy(label, "CLCK", 4);
        break;
    case IO_FB_E_TOT_0:
        memcpy(label, "Egy0", 4);
        break;
    case IO_FB_TDYN:
        memcpy(label, "TDYN", 4);
        break;
    case IO_FB_EREC:
        memcpy(label, "EREC", 4);
        break;
    case IO_FB_GRADRHO:
        memcpy(label, "GRAD", 4);
        break;
    case IO_FB_TCOOL:
        memcpy(label, "TCOO", 4);
        break;
    case IO_FB_EKINREC:
        memcpy(label, "EKRC", 4);
        break;
    case IO_FB_TSTARTMP:
        memcpy(label, "TSMP", 4);
        break;
    case IO_DM_AVE_VEL:
        memcpy(label, "DMVE", 4);
        break;
    case IO_DM_AVE_SIG:
        memcpy(label, "DMSI", 4);
        break;
    case IO_DM_NPART:
        memcpy(label, "DMNP", 4);
        break;
    case IO_LMBCR_pNORM:
        memcpy(label, "CRpN", 4);
        break;
    case IO_LMBCR_eNORM:
        memcpy(label, "CReN", 4);
        break;
    case IO_LMBCR_pSLOPE:
        memcpy(label, "CRpS", 4);
        break;
    case IO_LMBCR_eSLOPE:
        memcpy(label, "CReS", 4);
        break;
    case IO_LMBCR_pCUT:
        memcpy(label, "CRpC", 4);
        break;
    case IO_LMBCR_eCUT:
        memcpy(label, "CReC", 4);
        break;
    case IO_LMBCR_pPRESSURE:
        memcpy(label, "CRpP", 4);
        break;
    case IO_LMBCR_ePRESSURE:
        memcpy(label, "CReP", 4);
        break;
    case IO_CRP_pmax:
        memcpy(label, "CRpm", 4);
        break;
    case IO_RHO_OLD:
        memcpy(label, "RHOO", 4);
        break;
    case IO_LMBCR_eSYNCHROTRON:
        memcpy(label, "SYNE", 4);
        break;
    case IO_AGS_SOFT:
        memcpy(label, "AGSH", 4);
        break;
    case IO_AGS_DENS:
        memcpy(label, "AGSD", 4);
        break;
    case IO_AGS_ZETA:
        memcpy(label, "AGSZ", 4);
        break;
    case IO_AGS_OMEGA:
        memcpy(label, "AGSO", 4);
        break;
    case IO_AGS_CORR:
        memcpy(label, "AGSC", 4);
        break;
    case IO_AGS_NGBS:
        memcpy(label, "AGSN", 4);
        break;
    case IO_GRADENERGY:
        memcpy(label, "GRDU", 4);
        break;
    case IO_GRADPRESSURE:
        memcpy(label, "GRDP", 4);
        break;
    case IO_MFM_GRADIENTS_VX:
        memcpy(label, "MGVX", 4);
        break;
    case IO_MFM_GRADIENTS_VY:
        memcpy(label, "MGVY", 4);
        break;
    case IO_MFM_GRADIENTS_VZ:
        memcpy(label, "MGVZ", 4);
        break;
    case IO_MFM_GRADIENTS_RHO:
        memcpy(label, "MGRH", 4);
        break;
    case IO_MFM_GRADIENTS_U:
        memcpy(label, "MGU ", 4);
        break;
    case IO_MFM_GRADIENTS_BX:
        memcpy(label, "MGBX", 4);
        break;
    case IO_MFM_GRADIENTS_BY:
        memcpy(label, "MGBY", 4);
        break;
    case IO_MFM_GRADIENTS_BZ:
        memcpy(label, "MGBZ", 4);
        break;
    case IO_MFM_GRADIENTS_PHI:
        memcpy(label, "MGPH", 4);
        break;
    case IO_RHOSTAR:
        memcpy(label, "RHOS", 4);
        break;
    case IO_HSMLSTAR:
        memcpy(label, "SMTS", 4);
        break;
    case IO_NEIGHSTAR:
        memcpy(label, "NEIS", 4);
        break;
    case IO_DUSTL:
        memcpy(label, "DSTL", 4);
        break;
    case IO_DUSTS:
        memcpy(label, "DSTS", 4);
        break;
    case IO_DVEL:
        memcpy(label, "DVEL", 4);
        break;
    case IO_DFRC:
        memcpy(label, "DFRC", 4);
        break;
    case IO_DRAG:
        memcpy(label, "DRAG", 4);
        break;
    case IO_LASTENTRY:
        ENDRUN("Last entry in get_Tab_IO_Label");
        break;
    default:
        VERBOSE(1, "Warning in getting Tab IO Label: case unknown (blocknr = %d)", blocknr);
    }
}

/**
 * @brief Retrieves the name of the I/O data block corresponding to a given identifier.
 *
 * This function maps an enumerated I/O field identifier (`blocknr`) to a human-readable string that represents the type
 * of data associated with that identifier. The function updates the provided buffer (`buf`) with the corresponding
 * dataset name. If the provided `blocknr` does not match any known case, a warning is logged.
 *
 * @param blocknr The identifier for the data block whose name is to be retrieved. This is an enumerated type
 * (`iofields`) that specifies the type of data.
 * @param buf A pointer to a character array where the dataset name will be written.
 */
void get_dataset_name(enum iofields blocknr, char *buf)
{
    strcpy(buf, "default");

    switch (blocknr)
    {
    case IO_POS:
        strcpy(buf, "Coordinates");
        break;
    case IO_VEL:
        strcpy(buf, "Velocities");
        break;
    case IO_ID:
        strcpy(buf, "ParticleIDs");
        break;
    case IO_MASS:
        strcpy(buf, "Masses");
        break;
    case IO_U:
        strcpy(buf, "InternalEnergy");
        break;
    case IO_RHO:
        strcpy(buf, "Density");
        break;
    case IO_NE:
        strcpy(buf, "ElectronAbundance");
        break;
    case IO_NH:
        strcpy(buf, "NeutralHydrogenAbundance");
        break;
    case IO_HII:
        strcpy(buf, "HII");
        break;
    case IO_HeI:
        strcpy(buf, "HeI");
        break;
    case IO_HeII:
        strcpy(buf, "HeII");
        break;
    case IO_HeIII:
        strcpy(buf, "HeIII");
        break;
    case IO_H2I:
        strcpy(buf, "H2I");
        break;
    case IO_H2II:
        strcpy(buf, "H2II");
        break;
    case IO_HM:
        strcpy(buf, "HM");
        break;
    case IO_HD:
        strcpy(buf, "HD  ");
        break;
    case IO_DI:
        strcpy(buf, "DI  ");
        break;
    case IO_DII:
        strcpy(buf, "DII ");
        break;
    case IO_HeHII:
        strcpy(buf, "HeHp");
        break;
    case IO_DELAYTIME:
        strcpy(buf, "DelayTime");
        break;
    case IO_DECOUPLE_TIME_AGN:
        strcpy(buf, "Decoupling Time of AGN Wind");
        break;
    case IO_HSML:
        strcpy(buf, "SmoothingLength");
        break;
    case IO_SFR:
        strcpy(buf, "StarFormationRate");
        break;
    case IO_AGE:
        strcpy(buf, "StellarFormationTime");
        break;
    case IO_HSMS:
        strcpy(buf, "StellarSmoothingLength");
        break;
    case IO_ACRS:
        strcpy(buf, "StellarSpreadingLength");
        break;
    case IO_Z:
        strcpy(buf, "Metallicity");
        break;
    case IO_POT:
        strcpy(buf, "Potential");
        break;
    case IO_PHIDOT:
        strcpy(buf, "DPotentialDt");
        break;
    case IO_ACCEL:
        strcpy(buf, "Acceleration");
        break;
    case IO_DTENTR:
        strcpy(buf, "RateOfChangeOfEntropy");
        break;
    case IO_STRESSDIAG:
        strcpy(buf, "DiagonalStressTensor");
        break;
    case IO_STRESSOFFDIAG:
        strcpy(buf, "OffDiagonalStressTensor");
        break;
    case IO_STRESSBULK:
        strcpy(buf, "BulkStressTensor");
        break;
    case IO_SHEARCOEFF:
        strcpy(buf, "ShearCoefficient");
        break;
    case IO_PRESSURE_ANISO:
        strcpy(buf, "PressureAnisotropy");
        break;
    case IO_ENERGY_VISC:
        strcpy(buf, "ViscousHeating");
        break;
    case IO_TSTP:
        strcpy(buf, "TimeStep");
        break;
    case IO_BFLD:
        strcpy(buf, "MagneticField");
        break;
    case IO_GRADU:
        strcpy(buf, "GradientOfU");
        break;
    case IO_DBDT:
        strcpy(buf, "RateOfChangeOfMagneticField");
        break;
    case IO_VRMS:
        strcpy(buf, "RMSVelocity");
        break;
    case IO_VBULK:
        strcpy(buf, "BulkVelocity");
        break;
    case IO_VRAD:
        strcpy(buf, "RMSRadialVelocity");
        break;
    case IO_VTAN:
        strcpy(buf, "RMSTangentialVelocity");
        break;
    case IO_MAINHALO:
        strcpy(buf, "MainHaloIndex");
        break;
    case IO_TRUENGB:
        strcpy(buf, "TrueNumberOfNeighbours");
        break;
    case IO_WNGB:
        strcpy(buf, "WeigthedNumberOfNeighbours");
        break;
    case IO_DPP:
        strcpy(buf, "MagnetosReaccCoefficient");
        break;
    case IO_VDIV:
        strcpy(buf, "VelocityDivergence");
        break;
    case IO_VROT:
        strcpy(buf, "VelocityCurl");
        break;
    case IO_VORT:
        strcpy(buf, "Vorticity");
        break;
    case IO_GRADIENT_ORDER:
        strcpy(buf, "GradientOrder");
        break;
    case IO_GRADIENT_DISTANCEMATRIX:
        strcpy(buf, "GradientDistanceMatrix");
        break;
    case IO_GRADIENT_VELOCITYMATRIX:
        strcpy(buf, "GradientVelocityMatrix");
        break;
    case IO_DIVB:
        strcpy(buf, "DivergenceOfMagneticField");
        break;
    case IO_ABVC:
        strcpy(buf, "ArtificialViscosity");
        break;
    case IO_ABVR:
        strcpy(buf, "ArtificialViscosityR");
        break;
    case IO_ABVH:
        strcpy(buf, "ArtificialViscosityh2A");
        break;
    case IO_ACVC:
        strcpy(buf, "ArtificialConductivity");
        break;
    case IO_AMDC:
        strcpy(buf, "ArtificialMagneticDissipatio");
        break;
    case IO_PHI:
        strcpy(buf, "DivBcleaningFunctionPhi");
        break;
    case IO_XPHI:
        strcpy(buf, "ColdGasFraction_PHI");
        break;
    case IO_GRADPSI:
        strcpy(buf, "DivBcleaningFunctionGradPsi");
        break;
    case IO_GRADPHI:
        strcpy(buf, "DivBcleaningFunctionGradPhi");
        break;
    case IO_ROTB:
        strcpy(buf, "RotationB");
        break;
    case IO_SROTB:
        strcpy(buf, "SmoothedRotationB");
        break;
    case IO_COOLRATE:
        strcpy(buf, "CoolingRate");
        break;
    case IO_CONDRATE:
        strcpy(buf, "ConductionRate");
        break;
    case IO_COOLTIME:
        strcpy(buf, "CoolingTime");
        break;
    case IO_DENN:
        strcpy(buf, "Denn");
        break;
    case IO_BHMASS:
        strcpy(buf, "BH_Mass");
        break;
    case IO_ACRB:
        strcpy(buf, "BH_AccreationLength");
        break;
    case IO_BHMDOT:
        strcpy(buf, "BH_Mdot");
        break;
    case IO_BH_Kin_ConeAxis:
        strcpy(buf, "BH_Unit_Vector_for_AGN_Wind_Kick");
        break;
    case IO_BHPROGS:
        strcpy(buf, "BH_NProgs");
        break;
    case IO_BHSPIN:
        strcpy(buf, "BH_Spin");
        break;
    case IO_BHETADISK:
        strcpy(buf, "BH_AccretionDiskEfficiency");
        break;
    case IO_BHMBUB:
        strcpy(buf, "BH_Mass_bubbles");
        break;
    case IO_BHMINI:
        strcpy(buf, "BH_Mass_ini");
        break;
    case IO_BHMRAD:
        strcpy(buf, "BH_Mass_radio");
        break;
    case IO_MAXSIGNALVEL:
        strcpy(buf, "MaximumSignalVelocity");
        break;
    case IO_MACH:
        strcpy(buf, "MachNumber");
        break;
    case IO_SHSPEED:
        strcpy(buf, "ShockSpeed");
        break;
    case IO_SHCOMPRESS:
        strcpy(buf, "ShockCompressionRatio");
        break;
    case IO_SHNORMAL:
        strcpy(buf, "ShockNormal");
        break;
    case IO_SHRHOUP:
        strcpy(buf, "ShockUpstrDensity");
        break;
    case IO_SHPRESUP:
        strcpy(buf, "ShockUpstrPressure");
        break;
    case IO_SHPRESDOWN:
        strcpy(buf, "ShockDownstrPressure");
        break;
    case IO_SHVELUP:
        strcpy(buf, "ShockUpstrVelocity");
        break;
    case IO_SHVELDOWN:
        strcpy(buf, "ShockDownstrVelocity");
        break;
    case IO_MACH_ALFVEN:
        strcpy(buf, "AlfvenMachNumber");
        break;
    case IO_SHALFVENUP:
        strcpy(buf, "ShockUpstrAlfven");
        break;
    case IO_SHALFVENDOWN:
        strcpy(buf, "ShockDownstrAlfven");
        break;
    case IO_SHOBLIQUITY:
        strcpy(buf, "ShockObliquity");
        break;
    case IO_SECONDORDERMASS:
        strcpy(buf, "2lpt-mass");
        break;
    case IO_DMHSML:
        strcpy(buf, "DM Hsml");
        break;
    case IO_DMDENSITY:
        strcpy(buf, "DM Density");
        break;
    case IO_DMVELDISP:
        strcpy(buf, "DM Velocity Dispersion");
        break;
    case IO_Zs:
        strcpy(buf, "Mass of Metals");
        break;
    case IO_ContribII:
        strcpy(buf, "Contribution by SNII");
        break;
    case IO_ContribIa:
        strcpy(buf, "Contribution by SNIa");
        break;
    case IO_ContribAGB:
        strcpy(buf, "Contribution by AGB");
        break;
    case IO_ZAGE:
        strcpy(buf, "Metallicity-averaged time");
        break;
    case IO_ZAGE_LLV:
        strcpy(buf, "long-living-Metallicity-averaged time");
        break;
    case IO_iMass:
        strcpy(buf, "SSPInitialMass");
        break;
    case IO_CLDX:
        strcpy(buf, "CloudFraction");
        break;
    case IO_HTEMP:
        strcpy(buf, "HotPhaseTemperature");
        break;
    case IO_TEMP:
        strcpy(buf, "Temperature");
        break;
    case IO_CONTRIB:
        strcpy(buf, "TrackContributes");
        break;
    case IO_ZSMOOTH:
        strcpy(buf, "smoothed metallicity");
        break;
    case IO_allZSMOOTH:
        strcpy(buf, "smoothed metallicities (all elements)");
        break;
    case IO_FB_M_H:
        strcpy(buf, "Hotmass");
        break;
    case IO_FB_M_C:
        strcpy(buf, "Coldmass");
        break;
    case IO_FB_M_MO:
        strcpy(buf, "Molecularmass");
    case IO_FB_E_H:
        strcpy(buf, "Hotenergy");
        break;
    case IO_FB_M_SF:
        strcpy(buf, "SFMass");
        break;
    case IO_FB_MF:
        strcpy(buf, "MultiPhaseSteps");
        break;
    case IO_FB_NMF:
        strcpy(buf, "NumTimesInMF");
        break;
    case IO_FB_EOUT:
        strcpy(buf, "FBEnergyToOther");
        break;
    case IO_FB_EREC:
        strcpy(buf, "FBEnergyFromOther");
        break;
    case IO_FB_CLOCK:
        strcpy(buf, "MultiPhaseClock");
        break;
    case IO_FB_E_TOT_0:
        strcpy(buf, "MultiPhaseEgyTot0");
        break;
    case IO_FB_TDYN:
        strcpy(buf, "ColdPhaseTDyn");
        break;
    case IO_FB_GRADRHO:
        strcpy(buf, "DensityGradient");
        break;
    case IO_FB_TCOOL:
        strcpy(buf, "MPExitCoolingTime");
        break;
    case IO_FB_EKINREC:
        strcpy(buf, "MPKineticEnergyFromLastSnap");
        break;
    case IO_FB_TSTARTMP:
        strcpy(buf, "MP_t_startMP");
        break;
    case IO_DM_AVE_VEL:
        strcpy(buf, "DMaveVel");
        break;
    case IO_DM_AVE_SIG:
        strcpy(buf, "DMaveSig");
        break;
    case IO_DM_NPART:
        strcpy(buf, "DMnumpart");
        break;
    case IO_LMBCR_pNORM:
        strcpy(buf, "LMBCRpNormalization");
        break;
    case IO_LMBCR_eNORM:
        strcpy(buf, "LMBCReNormalization");
        break;
    case IO_LMBCR_pSLOPE:
        strcpy(buf, "LMBCRpSlope");
        break;
    case IO_LMBCR_eSLOPE:
        strcpy(buf, "LMBCReSlope");
        break;
    case IO_LMBCR_pCUT:
        strcpy(buf, "LMBCRpCut");
        break;
    case IO_LMBCR_eCUT:
        strcpy(buf, "LMBCReCut");
        break;
    case IO_LMBCR_pPRESSURE:
        strcpy(buf, "LMBCRpPressure");
        break;
    case IO_LMBCR_ePRESSURE:
        strcpy(buf, "LMBCRePressure");
        break;
    case IO_CRP_pmax:
        strcpy(buf, "LMBCRpPmax");
        break;
    case IO_RHO_OLD:
        strcpy(buf, "DensityOld");
        break;
    case IO_LMBCR_eSYNCHROTRON:
        strcpy(buf, "LMBCReSynchrotron");
        break;
    case IO_AGS_SOFT:
        strcpy(buf, "AGS-Softening");
        break;
    case IO_AGS_DENS:
        strcpy(buf, "AGS-Density");
        break;
    case IO_AGS_ZETA:
        strcpy(buf, "AGS-Zeta");
        break;
    case IO_AGS_OMEGA:
        strcpy(buf, "AGS-Omega");
        break;
    case IO_AGS_CORR:
        strcpy(buf, "AGS-Correction");
        break;
    case IO_AGS_NGBS:
        strcpy(buf, "AGS-Neighbours");
        break;
    case IO_GRADENERGY:
        strcpy(buf, "Internal Energy Gradient");
        break;
    case IO_GRADPRESSURE:
        strcpy(buf, "Pressure Gradient");
        break;
    case IO_MFM_GRADIENTS_VX:
        strcpy(buf, "Gradient of x-velocity for MFM");
        break;
    case IO_MFM_GRADIENTS_VY:
        strcpy(buf, "Gradient of y-velocity for MFM");
        break;
    case IO_MFM_GRADIENTS_VZ:
        strcpy(buf, "Gradient of z-velocity for MFM");
        break;
    case IO_MFM_GRADIENTS_RHO:
        strcpy(buf, "Gradient of density for MFM");
        break;
    case IO_MFM_GRADIENTS_U:
        strcpy(buf, "Gradient of specific internal energy for MFM");
        break;
    case IO_MFM_GRADIENTS_BX:
        strcpy(buf, "Gradient of x-magnetic field for MFM");
        break;
    case IO_MFM_GRADIENTS_BY:
        strcpy(buf, "Gradient of y-magnetic field for MFM");
        break;
    case IO_MFM_GRADIENTS_BZ:
        strcpy(buf, "Gradient of z-magnetic field for MFM");
        break;
    case IO_MFM_GRADIENTS_PHI:
        strcpy(buf, "Gradient of phi dedner cleaning function MFM");
        break;
    case IO_RHOSTAR:
        strcpy(buf, "StellarDensityAroundStars");
        break;
    case IO_HSMLSTAR:
        strcpy(buf, "SmoothingLengthForStellarDensity");
        break;
    case IO_NEIGHSTAR:
        strcpy(buf, "NumberOfNeighboursForStellarDensity");
        break;
    case IO_DUSTL:
        strcpy(buf, "Mass of large dust grains");
        break;
    case IO_DUSTS:
        strcpy(buf, "Mass of small dust grains");
        break;
    case IO_DVEL:
        strcpy(buf, "DeltaVelocities");
        break;
    case IO_DFRC:
        strcpy(buf, "s");
        break;
    case IO_DRAG:
        strcpy(buf, "DragCoefficient");
        break;
    case IO_LASTENTRY:
        ENDRUN("Last entry in get_dataset_name");
        break;
    default:
        VERBOSE(1, "Warning in getting dataset name: case unknown (blocknr = %d)", blocknr);
    }
}

/**
 * @brief Writes a snapshot file containing data from specified processors.
 *
 * This function handles the creation and writing of a snapshot file that includes data from processors ranging from
 * `writeTask` to `lastTask`. The processor specified by `writeTask` is responsible for the actual writing operation.
 * The snapshot file is organized into several sections:
 *
 * - Header: Contains metadata about the snapshot.
 * - Particle Data:** Includes particle positions, velocities, and IDs.
 * - Masses: Writes particle masses for types with zero entries in `MassTable`.
 * - Internal Energies and Density: For SPH particles, it writes internal energies and density.
 * - Cooling Information: If cooling is enabled, it writes mean molecular weight and neutral hydrogen abundance for gas
 * particles.
 * - Additional Data: Includes SPH smoothing length and other blocks of information based on included physics and
 * compile-time flags.
 *
 * @param fname File name for the snapshot output.
 * @param writeTask The processor responsible for writing the snapshot file.
 * @param lastTask The last processor involved in the snapshot data gathering.
 */
void write_file(char *fname, int writeTask, int lastTask)
{
    unsigned int typelist[6];
    int n_for_this_task;
    size_t blockmaxlen;
    int ntot_type[6], nn[6];
    enum iofields blocknr;
    int blksize;
    MPI_Status status;
    FILE *fd = 0;

#ifdef WRITE_KEY_FILES
    int NKeys_file[6];
    unsigned int TotNumKeysFile;
    struct io_header key_header;
    FILE *FdKey;
    char buf_key[300];
    struct info_block *KeyInfoBlock;
    int *comm_point_int, *data_point_int, size_of_element, write_offset[6];
    peanokey *comm_point_key, *data_point_key;
#define SKIP_KEY                                                                                                       \
    {                                                                                                                  \
        my_fwrite(&blksize, sizeof(int), 1, FdKey);                                                                    \
    }
#endif // WRITE_KEY_FILES

#ifdef HAVE_HDF5
    hid_t hdf5_file = 0, hdf5_grp[6], hdf5_headergrp = 0, hdf5_dataspace_memory;
    hid_t hdf5_datatype = 0, hdf5_dataspace_in_file = 0, hdf5_dataset = 0;
    herr_t hdf5_status;
    hsize_t dims[2], count[2], start[2];
    int rank = 0, pcsum = 0;
    char buf[500];
#endif // HAVE_HDF5

#if defined(LT_SEvDbg) || defined(LT_TRACK_CONTRIBUTES) || defined(LT_POPIII_FLAGS) || defined(LT_SMOOTH_Z)
#ifndef HAVE_HDF5
    char buf[300];
#endif // HAVE_HDF5

#ifdef LT_SEvDbg
    FILE *fd_dbg = 0x0;
#endif // LT_SEvDbg

#ifdef LT_TRACK_CONTRIBUTES
    FILE *FdTrck;
    FILE *fd_trck_back;
#define SKIP_TRCK                                                                                                      \
    {                                                                                                                  \
        my_fwrite(&blksize, sizeof(int), 1, FdTrck);                                                                   \
    }
#endif // LT_TRACK_CONTRIBUTES

#ifdef LT_SMOOTH_Z
    FILE *FdZsmooth;
    FILE *fd_zsmooth_back;
#define SKIP_ZSMOOTH                                                                                                   \
    {                                                                                                                  \
        my_fwrite(&blksize, sizeof(int), 1, FdZsmooth);                                                                \
    }
#endif // LT_SMOOTH_Z
#endif // defined(LT_SEvDbg) || defined(LT_TRACK_CONTRIBUTES) || defined(LT_POPIII_FLAGS) || defined(LT_SMOOTH_Z)

#ifdef GM_MUPPI
    FILE *FdMuppi;
    FILE *fd_muppi_back;
    char bfr[500];
#endif // GM_MUPPI

#define SKIP                                                                                                           \
    {                                                                                                                  \
        my_fwrite(&blksize, sizeof(int), 1, fd);                                                                       \
    }

#ifdef SUBFIND_RESHUFFLE_AND_POTENTIAL
    FILE *fd_pot = 0;
#define SKIP_POT                                                                                                       \
    {                                                                                                                  \
        my_fwrite(&blksize, sizeof(int), 1, fd_pot);                                                                   \
    }
#endif // SUBFIND_RESHUFFLE_AND_POTENTIAL

    /* determine particle numbers of each type in file */

    if (ThisTask == writeTask)
    {
        for (int n = 0; n < 6; n++)
        {
            ntot_type[n] = n_type[n];
        }
#ifdef WRITE_KEY_FILES
        for (int n = 0; n < 6; n++)
        {
            write_offset[n] = 0;
        }
#endif // WRITE_KEY_FILES

        for (int task = writeTask + 1; task <= lastTask; task++)
        {
            MPI_Recv(&nn[0], 6, MPI_INT, task, TAG_LOCALN, MYMPI_COMM_WORLD, &status);
#ifdef WRITE_KEY_FILES
            MPI_Send(&ntot_type[0], 6, MPI_INT, task, TAG_WRT_OFF, MYMPI_COMM_WORLD);
#endif // WRITE_KEY_FILES
            for (int n = 0; n < 6; n++)
            {
                ntot_type[n] += nn[n];
            }
        }

        for (int task = writeTask + 1; task <= lastTask; task++)
        {
            MPI_Send(&ntot_type[0], 6, MPI_INT, task, TAG_N, MYMPI_COMM_WORLD);
        }
    }
    else
    {
        MPI_Send(&n_type[0], 6, MPI_INT, writeTask, TAG_LOCALN, MYMPI_COMM_WORLD);
#ifdef WRITE_KEY_FILES
        MPI_Recv(&write_offset[0], 6, MPI_INT, writeTask, TAG_WRT_OFF, MYMPI_COMM_WORLD, &status);
#endif // WRITE_KEY_FILES
        MPI_Recv(&ntot_type[0], 6, MPI_INT, writeTask, TAG_N, MYMPI_COMM_WORLD, &status);
    }

#ifdef WRITE_KEY_FILES
    if (ThisTask == writeTask)
    {
        for (int n = 0; n < 6; n++)
        {
            NKeys_file[n] = NKeys[n];
        }

        for (int task = writeTask + 1; task <= lastTask; task++)
        {
            MPI_Recv(&nn[0], 6, MPI_INT, task, TAG_LOCALN, MYMPI_COMM_WORLD, &status);
            for (int n = 0; n < 6; n++)
            {
                NKeys_file[n] += nn[n];
            }
        }

        for (int task = writeTask + 1; task <= lastTask; task++)
        {
            MPI_Send(&NKeys_file[0], 6, MPI_INT, task, TAG_N, MYMPI_COMM_WORLD);
        }
    }
    else
    {
        MPI_Send(&NKeys[0], 6, MPI_INT, writeTask, TAG_LOCALN, MYMPI_COMM_WORLD);
        MPI_Recv(&NKeys_file[0], 6, MPI_INT, writeTask, TAG_N, MYMPI_COMM_WORLD, &status);
    }

    TotNumKeysFile = 0;
    for (int n = 0; n < 6; n++)
    {
        TotNumKeysFile += NKeys_file[n];
    }
#endif // WRITE_KEY_FILES

    // fill file header
    for (int n = 0; n < 6; n++)
    {
        header.npart[n] = ntot_type[n];
        header.npartTotal[n] = (unsigned int)ntot_type_all[n];
        header.npartTotalHighWord[n] = (unsigned int)(ntot_type_all[n] >> 32);
    }

#if defined(NEUTRINOS) && defined(OMIT_NEUTRINOS_IN_SNAPS)
    if (DumpFlag != 2)
    {
        header.npart[2] = 0;
        header.npartTotal[2] = 0;
        header.npartTotalHighWord[2] = 0;
    }
#endif // defined(NEUTRINOS) && defined(OMIT_NEUTRINOS_IN_SNAPS)

    if (header.flag_ic_info == FLAG_SECOND_ORDER_ICS)
    {
        header.flag_ic_info = FLAG_EVOLVED_2LPT;
    }

    if (header.flag_ic_info == FLAG_ZELDOVICH_ICS)
    {
        header.flag_ic_info = FLAG_EVOLVED_ZELDOVICH;
    }

    if (header.flag_ic_info == FLAG_NORMALICS_2LPT)
    {
        header.flag_ic_info = FLAG_EVOLVED_2LPT;
    }

    if (header.flag_ic_info == 0 && All.ComovingIntegrationOn != 0)
    {
        header.flag_ic_info = FLAG_EVOLVED_ZELDOVICH;
    }

    for (int n = 0; n < 6; n++)
    {
        header.mass[n] = All.MassTable[n];
    }

    header.time = All.Time;

    if (All.ComovingIntegrationOn)
    {
        header.redshift = 1.0 / All.Time - 1;
    }
    else
    {
        header.redshift = 0;
    }

    header.flag_sfr = 0;
    header.flag_feedback = 0;
    header.flag_cooling = 0;
    header.flag_stellarage = 0;
    header.flag_metals = 0;
    header.flag_entropy_instead_u = 0;

#ifdef COOLING
    header.flag_cooling = 1;
#endif // COOLING

#ifdef SFR
    header.flag_sfr = 1;
    header.flag_feedback = 1;
#ifdef STELLARAGE
    header.flag_stellarage = 1;
#endif // STELLARAGE
#ifdef METALS
    header.flag_metals = 1;
#endif // METALS
// #ifdef LT_STELLAREVOLUTION
// header.flag_stellarevolution = 2;
// #endif // LT_STELLAREVOLUTION
#endif // SFR

    header.num_files = All.NumFilesPerSnapshot;
    header.BoxSize = All.BoxSize;
    header.Omega0 = All.Omega0;
    header.OmegaLambda = All.OmegaLambda;
    header.HubbleParam = All.HubbleParam;

#ifdef OUTPUT_IN_DOUBLEPRECISION
    header.flag_doubleprecision = 1;
#else // OUTPUT_IN_DOUBLEPRECISION
    header.flag_doubleprecision = 0;
#endif // OUTPUT_IN_DOUBLEPRECISION

#ifdef LT_STELLAREVOLUTION
    for (int n = 0; n < std::min(15, LT_NMet); n++)
    {
        header.names[n][0] = MetNames[n][0];
        header.names[n][1] = MetNames[n][1];
    }
    for (int n = LT_NMet - 1; n < 15; n++)
    {
        header.names[n][0] = ' ';
        header.names[n][1] = ' ';
    }
#endif // LT_STELLAREVOLUTION

    /* open file and write header */
#ifdef WRITE_KEY_FILES
    key_header = header;
    for (int n = 0; n < 6; n++)
    {
        key_header.npart[n] = NKeys_file[n];
        key_header.npartTotal[n] = (unsigned int)NKeysTotal[n];
        key_header.npartTotalHighWord[n] = (unsigned int)(NKeysTotal[n] >> 32);
    }
    for (int n = 0; n < 3; n++)
    {
        key_header.mass[n] = DomainCorner[n];
    }
    key_header.mass[3] = DomainFac;
    for (int n = 4; n < 6; n++)
    {
        key_header.mass[n] = 0;
    }
    key_header.flag_feedback = BITS_PER_DIMENSION_SAVE_KEYS;
#endif // WRITE_KEY_FILES

    if (ThisTask == writeTask)
    {
        if (All.SnapFormat == 3)
        {
#ifdef HAVE_HDF5
            sprintf(buf, "%s.hdf5", fname);
            hdf5_file = H5Fcreate(buf, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);

            hdf5_headergrp = H5Gcreate2(hdf5_file, "/Header", 0, H5P_DEFAULT, H5P_DEFAULT);

            for (int type = 0; type < 6; type++)
            {
                if (header.npart[type] > 0)
                {
                    sprintf(buf, "/PartType%d", type);
                    hdf5_grp[type] = H5Gcreate2(hdf5_file, buf, 0, H5P_DEFAULT, H5P_DEFAULT);
                }
            }
            write_header_attributes_in_hdf5(hdf5_headergrp);
#endif // HAVE_HDF5
        }
        else
        {
            if (!(fd = fopen(fname, "w")))
            {
                ENDRUN_ANY("can't open file `%s' for writing snapshot.", fname);
            }

            // write header
            if (All.SnapFormat == 2)
            {
                blksize = sizeof(int) + 4 * sizeof(char);
                SKIP;
                my_fwrite((void *)"HEAD", sizeof(char), 4, fd);
                int nextblock = sizeof(header) + 2 * sizeof(int);
                my_fwrite(&nextblock, sizeof(int), 1, fd);
                SKIP;
            }

            blksize = sizeof(header);
            SKIP;
            my_fwrite(&header, sizeof(header), 1, fd);
            SKIP;
#ifdef WRITE_KEY_FILES
            sprintf(buf_key, "%s.key", fname);
            FdKey = fopen(buf_key, "w");
            if (All.SnapFormat == 2)
            {
                blksize = sizeof(int) + 4 * sizeof(char);
                SKIP_KEY;
                my_fwrite((void *)"HEAD", sizeof(char), 4, FdKey);
                int nextblock = sizeof(header) + 2 * sizeof(int);
                my_fwrite(&nextblock, sizeof(int), 1, FdKey);
                SKIP_KEY;
            }

            blksize = sizeof(key_header);
            SKIP_KEY;
            my_fwrite(&key_header, sizeof(header), 1, FdKey);
            SKIP_KEY;
#endif // WRITE_KEY_FILES
        }
#ifdef SUBFIND_RESHUFFLE_AND_POTENTIAL
        /* GM: this DOES NOT ALWAYS works. For the moment I patch it brutally
           char fname_pot[1000], *s_split_1, *s_split_2;

           s_split_1 = strtok(fname, ".");
           s_split_2 = strtok(NULL, " ,");

           sprintf(fname_pot, "%s_pot.%s", s_split_1, s_split_2); */
        sprintf(fname_pot, "snap_potential");
        if (!(fd_pot = fopen(fname_pot, "w")))
        {
            ENDRUN_ANY("can't open file `%s' for writing pot_snapshot. ", fname_pot);
        }
#endif // SUBFIND_RESHUFFLE_AND_POTENTIAL
#ifdef LT_SEvDbg
        sprintf(buf, "%s.dbg", fname);
        fd_dbg = fopen(buf, "w");
#endif // LT_SEvDbg
#ifdef LT_TRACK_CONTRIBUTES
        sprintf(buf, "%s.trck", fname);
        if ((FdTrck = fopen(buf, "w")) == 0x0)
        {
            ENDRUN_ANY("Task %d : it was impossible to open file %s ", ThisTask, buf);
        }
        blksize = 6 * sizeof(int);
        SKIP_TRCK;

        my_fwrite(&header.npart[0], sizeof(int), 1, FdTrck);
        my_fwrite(&header.npart[4], sizeof(int), 1, FdTrck);
        my_fwrite(&PowerBase, sizeof(int), 1, FdTrck);
        blksize = LT_Nbits;
        my_fwrite(&blksize, sizeof(int), 1, FdTrck);
        blksize = LT_power10_Nbits;
        my_fwrite(&blksize, sizeof(int), 1, FdTrck);
        blksize = SFs_dim;
        my_fwrite(&blksize, sizeof(int), 1, FdTrck);

        blksize = 6 * sizeof(int);
        SKIP_TRCK;
        fd_trck_back = fd;
#endif // LT_TRACK_CONTRIBUTES
#ifdef LT_SMOOTH_Z
        sprintf(buf, "%s.zsmooth", fname);
        if ((FdZsmooth = fopen(buf, "w")) == 0x0)
        {
            ENDRUN_ANY("Task %d : it was impossible to open file %s ", ThisTask, buf);
        }
#ifndef LT_SMOOTHZ_IN_IMF_SWITCH
        blksize = 4;
        SKIP_ZSMOOTH;
        my_fwrite(&header.npart[0], sizeof(int), 1, FdZsmooth);
#else // LT_SMOOTHZ_IN_IMF_SWITCH
        blksize = 8;
        SKIP_ZSMOOTH;
        my_fwrite(&header.npart[0], sizeof(int), 1, FdZsmooth);
        my_fwrite(&header.npart[4], sizeof(int), 1, FdZsmooth);
        blksize = 8;
#endif // LT_SMOOTHZ_IN_IMF_SWITCH
        SKIP_ZSMOOTH;
        fd_zsmooth_back = fd;
#endif // LT_SMOOTH_Z

#ifdef GM_MUPPI
        sprintf(bfr, "%s.muppi", fname);
        if ((FdMuppi = fopen(bfr, "w")) == 0x0)
        {
            ENDRUN_ANY("Task %d : it was impossible to open file %s ", ThisTask, bfr);
        }
        fd_muppi_back = fd;

#endif // GM_MUPPI
    }

#ifndef GM_MUPPI
    FILE *FdMuppi = 0x0;
#endif // GM_MUPPI

    // create IO-matrix
    IO_Matrix_class IOMatrixClass(FdMuppi);

    int npart;
    if ((All.SnapFormat == 1 || All.SnapFormat == 2) && ThisTask == writeTask)
    {
        n_info = 0;
        InfoBlock = (struct info_block *)mymalloc("InfoBlock", sizeof(struct info_block) * 10000);

        for (int bnr = 0; bnr < IO_LASTENTRY; bnr++)
        {
            blocknr = (enum iofields)bnr;

            // check if block is suposed to be written
            if (IOMatrixClass.IOmatrix[blocknr][3])
            {
                npart = get_particles_in_block(blocknr, &typelist[0]);

                if (npart > 0)
                {
                    for (int type = 0; type < 6; type++)
                    {
                        InfoBlock[n_info].is_present[type] = typelist[type];
                    }
                    char label[8];
                    InfoBlock[n_info].ndim = get_values_per_blockelement(blocknr);
                    get_Tab_IO_Label(blocknr, label);
                    for (int i = 0; i < 4; i++)
                    {
                        InfoBlock[n_info].label[i] = label[i];
                    }
                    switch (get_datatype_in_block(blocknr))
                    {
                    case 0:
                        if (InfoBlock[n_info].ndim <= 1)
                        {
                            memcpy(InfoBlock[n_info].type, "LONG    ", 8);
                        }
                        else
                        {
                            memcpy(InfoBlock[n_info].type, "LONGN   ", 8);
                        }
                        break;
                    case 1:
#ifdef OUTPUT_IN_DOUBLEPRECISION
                        if (InfoBlock[n_info].ndim <= 1)
                        {
                            memcpy(InfoBlock[n_info].type, "DOUBLE  ", 8);
                        }
                        else
                        {
                            memcpy(InfoBlock[n_info].type, "DOUBLEN ", 8);
                        }
                        break;
#else // OUTPUT_IN_DOUBLEPRECISION
                        if (InfoBlock[n_info].ndim <= 1)
                        {
                            memcpy(InfoBlock[n_info].type, "FLOAT   ", 8);
                        }
                        else
                        {
                            memcpy(InfoBlock[n_info].type, "FLOATN  ", 8);
                        }
                        break;
#endif // OUTPUT_IN_DOUBLEPRECISION
                    case 2:
                        if (InfoBlock[n_info].ndim <= 1)
                        {
                            memcpy(InfoBlock[n_info].type, "LLONG   ", 8);
                        }
                        else
                        {
                            memcpy(InfoBlock[n_info].type, "LLONGN  ", 8);
                        }
                        break;
                    }
                    n_info++;
                }
            }
        }

#ifdef WRITE_INFO_BLOCK
        if (All.SnapFormat == 2)
        {
            blksize = sizeof(int) + 4 * sizeof(char);
            SKIP;
            my_fwrite((void *)"INFO", sizeof(char), 4, fd);
            int nextblock = n_info * sizeof(struct info_block) + 2 * sizeof(int);
            my_fwrite(&nextblock, sizeof(int), 1, fd);
            SKIP;
        }
        blksize = n_info * sizeof(struct info_block);
        SKIP;
        my_fwrite(InfoBlock, sizeof(struct info_block), n_info, fd);
        SKIP;
#endif // WRITE_INFO_BLOCK
    }

    for (int bnr = 0; bnr < IO_LASTENTRY; bnr++)
    {
        blocknr = (enum iofields)bnr;

        // check if block is supposed to be written -> index 4 of matrix!
        if (IOMatrixClass.IOmatrix[blocknr][3])
        {
            int bytes_per_blockelement = get_bytes_per_blockelement(blocknr, 0);
            blockmaxlen = (size_t)((All.BufferSize * 1024 * 1024) / bytes_per_blockelement);
            npart = get_particles_in_block(blocknr, &typelist[0]);

            if (npart > 0)
            {
                if (ThisTask == 0)
                {
                    char buf[1000];
                    get_dataset_name(blocknr, buf);
                    VERBOSE_ALL(3, "writing block %d (%s)... ", bnr, buf);
                }

                if (ThisTask == writeTask)
                {
                    if (All.SnapFormat == 1 || All.SnapFormat == 2)
                    {
#ifdef LT_TRACK_CONTRIBUTES
                        if (blocknr == IO_CONTRIB)
                        {
                            fd = FdTrck;
                        }
#endif // LT_TRACK_CONTRIBUTES
#ifdef LT_SMOOTH_Z
#ifndef LT_SMOOTH_ALLMETALS
                        if (blocknr == IO_ZSMOOTH)
#else // LT_SMOOTH_ALLMETALS
                        if (blocknr == IO_allZSMOOTH)
#endif // LT_SMOOTH_ALLMETALS
                            fd = FdZsmooth;
#endif // LT_SMOOTH_Z

#ifdef GM_MUPPI
                        if (blocknr == IO_FB_EOUT || blocknr == IO_FB_EREC || blocknr == IO_FB_CLOCK ||
                            blocknr == IO_FB_E_TOT_0 || blocknr == IO_FB_TDYN || blocknr == IO_FB_TCOOL ||
                            blocknr == IO_FB_TSTARTMP || blocknr == IO_FB_EKINREC)
                        {
                            fd = FdMuppi;
                        }
#endif // GM_MUPPI

                        if (All.SnapFormat == 2)
                        {
                            char label[8];
#ifdef SUBFIND_RESHUFFLE_AND_POTENTIAL
                            if (blocknr == IO_POT)
                            {
                                blksize = sizeof(int) + 4 * sizeof(char);
                                SKIP_POT;
                                get_Tab_IO_Label(blocknr, label);
                                my_fwrite(label, sizeof(char), 4, fd_pot);
                                int nextblock = npart * bytes_per_blockelement + 2 * sizeof(int);
                                my_fwrite(&nextblock, sizeof(int), 1, fd_pot);
                                SKIP_POT;
                            }
                            else
                            {
                                blksize = sizeof(int) + 4 * sizeof(char);
                                SKIP;
                                get_Tab_IO_Label(blocknr, label);
                                my_fwrite(label, sizeof(char), 4, fd);
                                int nextblock = npart * bytes_per_blockelement + 2 * sizeof(int);
                                my_fwrite(&nextblock, sizeof(int), 1, fd);
                                SKIP;
                            }
#else // SUBFIND_RESHUFFLE_AND_POTENTIAL
                            blksize = sizeof(int) + 4 * sizeof(char);
                            SKIP;
                            get_Tab_IO_Label(blocknr, label);
                            my_fwrite(label, sizeof(char), 4, fd);
                            int nextblock = npart * bytes_per_blockelement + 2 * sizeof(int);
                            my_fwrite(&nextblock, sizeof(int), 1, fd);
                            SKIP;
#endif // SUBFIND_RESHUFFLE_AND_POTENTIAL
                        }

                        blksize = npart * bytes_per_blockelement;
#ifdef SUBFIND_RESHUFFLE_AND_POTENTIAL
                        if (blocknr == IO_POT)
                        {
                            SKIP_POT;
                        }
                        if (blocknr != IO_POT)
                        {
                            SKIP;
                        }
#else // SUBFIND_RESHUFFLE_AND_POTENTIAL
                        SKIP;
#endif // SUBFIND_RESHUFFLE_AND_POTENTIAL
                    }
                }

                for (int type = 0; type < 6; type++)
                {
                    if (typelist[type])
                    {
#ifdef HAVE_HDF5
#if defined(LT_TRACK_CONTRIBUTES) || defined(LT_SMOOTH_Z)
                        if (blocknr != IO_CONTRIB && blocknr != IO_ZSMOOTH && blocknr != IO_allZSMOOTH)
#endif // defined(LT_TRACK_CONTRIBUTES) || defined(LT_SMOOTH_Z)
                            if (ThisTask == writeTask && All.SnapFormat == 3 && header.npart[type] > 0)
                            {
                                switch (get_datatype_in_block(blocknr))
                                {
                                case 0:
                                    hdf5_datatype = H5Tcopy(H5T_NATIVE_UINT);
                                    break;
                                case 1:
#ifdef OUTPUT_IN_DOUBLEPRECISION
                                    hdf5_datatype = H5Tcopy(H5T_NATIVE_DOUBLE);
#else // OUTPUT_IN_DOUBLEPRECISION
                                hdf5_datatype = H5Tcopy(H5T_NATIVE_FLOAT);
#endif // OUTPUT_IN_DOUBLEPRECISION
                                    break;
                                case 2:
                                    hdf5_datatype = H5Tcopy(H5T_NATIVE_UINT64);
                                    break;
                                }

                                dims[0] = header.npart[type];
                                dims[1] = get_values_per_blockelement(blocknr);
                                if (dims[1] == 1)
                                {
                                    rank = 1;
                                }
                                else
                                {
                                    rank = 2;
                                }

                                get_dataset_name(blocknr, buf);

                                hdf5_dataspace_in_file = H5Screate_simple(rank, dims, NULL);
                                hdf5_dataset = H5Dcreate2(hdf5_grp[type], buf, hdf5_datatype, hdf5_dataspace_in_file,
                                                          H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                                pcsum = 0;
                            }
#endif // HAVE_HDF5

                        for (int task = writeTask, offset = 0; task <= lastTask; task++)
                        {
                            if (task == ThisTask)
                            {
                                n_for_this_task = n_type[type];

                                for (int p = writeTask; p <= lastTask; p++)
                                    if (p != ThisTask)
                                    {
                                        MPI_Send(&n_for_this_task, 1, MPI_INT, p, TAG_NFORTHISTASK, MYMPI_COMM_WORLD);
                                    }
                            }
                            else
                            {
                                MPI_Recv(&n_for_this_task, 1, MPI_INT, task, TAG_NFORTHISTASK, MYMPI_COMM_WORLD,
                                         &status);
                            }
                            while (n_for_this_task > 0)
                            {
                                int pc = n_for_this_task;

                                if (pc > (int)blockmaxlen)
                                {
                                    pc = blockmaxlen;
                                }

                                if (ThisTask == task)
                                {
                                    fill_write_buffer(blocknr, &offset, pc, type);
                                }

                                if (ThisTask == writeTask && task != writeTask)
                                {
                                    MPI_Recv(CommBuffer, bytes_per_blockelement * pc, MPI_BYTE, task, TAG_PDATA,
                                             MYMPI_COMM_WORLD, &status);
                                }

                                if (ThisTask != writeTask && task == ThisTask)
                                {
                                    MPI_Ssend(CommBuffer, bytes_per_blockelement * pc, MPI_BYTE, writeTask, TAG_PDATA,
                                              MYMPI_COMM_WORLD);
                                }

                                if (ThisTask == writeTask)
                                {
                                    if (All.SnapFormat == 3)
                                    {
#ifdef HAVE_HDF5
#if defined(LT_TRACK_CONTRIBUTES) || defined(LT_SMOOTH_Z)
                                        if (blocknr != IO_CONTRIB && blocknr != IO_ZSMOOTH && blocknr != IO_allZSMOOTH)
                                        {
#endif // if defined(LT_TRACK_CONTRIBUTES) || defined(LT_SMOOTH_Z)
                                            start[0] = pcsum;
                                            start[1] = 0;

                                            count[0] = pc;
                                            count[1] = get_values_per_blockelement(blocknr);
                                            pcsum += pc;

                                            H5Sselect_hyperslab(hdf5_dataspace_in_file, H5S_SELECT_SET, start, NULL,
                                                                count, NULL);

                                            dims[0] = pc;
                                            dims[1] = get_values_per_blockelement(blocknr);
                                            hdf5_dataspace_memory = H5Screate_simple(rank, dims, NULL);

                                            hdf5_status = H5Dwrite(hdf5_dataset, hdf5_datatype, hdf5_dataspace_memory,
                                                                   hdf5_dataspace_in_file, H5P_DEFAULT, CommBuffer);
                                            VERBOSE_IF(hdf5_status < 0, 0, "Writing hdf5 file failed");

                                            H5Sclose(hdf5_dataspace_memory);
#if defined(LT_TRACK_CONTRIBUTES) || defined(LT_SMOOTH_Z)
                                        }
#endif // if defined(LT_TRACK_CONTRIBUTES) || defined(LT_SMOOTH_Z)
#endif // HAVE_HDF5
                                    }
                                    else
                                    {
#ifdef SUBFIND_RESHUFFLE_AND_POTENTIAL
                                        if (blocknr == IO_POT)
                                        {
                                            my_fwrite(CommBuffer, bytes_per_blockelement, pc, fd_pot);
                                        }
                                        else
                                        {
                                            my_fwrite(CommBuffer, bytes_per_blockelement, pc, fd);
                                        }
#else // SUBFIND_RESHUFFLE_AND_POTENTIAL
                                        my_fwrite(CommBuffer, bytes_per_blockelement, pc, fd);
#endif // SUBFIND_RESHUFFLE_AND_POTENTIAL
                                    }
                                }
                                n_for_this_task -= pc;
                            }
                        }

#ifdef HAVE_HDF5
                        if (ThisTask == writeTask && All.SnapFormat == 3 && header.npart[type] > 0)
                        {
                            if (All.SnapFormat == 3)
                            {
                                H5Dclose(hdf5_dataset);
                                H5Sclose(hdf5_dataspace_in_file);
                                H5Tclose(hdf5_datatype);
                            }
                        }
#endif // HAVE_HDF5
                    }
                }
                if (ThisTask == writeTask)
                {
                    if (All.SnapFormat == 1 || All.SnapFormat == 2)
                    {
#ifdef SUBFIND_RESHUFFLE_AND_POTENTIAL
                        if (blocknr == IO_POT)
                        {
                            SKIP_POT;
                        }
                        if (blocknr != IO_POT)
                        {
                            SKIP;
                        }
#else // SUBFIND_RESHUFFLE_AND_POTENTIAL
                        SKIP;
#endif // SUBFIND_RESHUFFLE_AND_POTENTIAL
                    }
#ifdef LT_TRACK_CONTRIBUTES
                    if (blocknr == IO_CONTRIB)
                    {
                        fd = fd_trck_back;
                    }
#endif
#ifdef LT_SMOOTH_Z
#ifndef LT_SMOOTH_ALLMETALS
                    if (blocknr == IO_ZSMOOTH)
#else // if !defined(LT_SMOOTH_ALLMETALS)
                    if (blocknr == IO_allZSMOOTH)
#endif // if !defined(LT_SMOOTH_ALLMETALS)
                        fd = fd_zsmooth_back;
#endif // LT_SMOOTH_Z
#ifdef GM_MUPPI
                    if (blocknr == IO_FB_EOUT || blocknr == IO_FB_EREC || blocknr == IO_FB_CLOCK ||
                        blocknr == IO_FB_E_TOT_0 || blocknr == IO_FB_TDYN || blocknr == IO_FB_TCOOL ||
                        blocknr == IO_FB_TSTARTMP || blocknr == IO_FB_EKINREC)
                    {
                        fd = fd_muppi_back;
                    }
#endif // GM_MUPPI
                }
            }
        }
    }

    if ((All.SnapFormat == 1 || All.SnapFormat == 2) && ThisTask == writeTask)
    {
#ifndef WRITE_INFO_BLOCK
        if (All.SnapFormat == 2)
        {
            blksize = sizeof(int) + 4 * sizeof(char);
            SKIP;
            my_fwrite((void *)"INFO", sizeof(char), 4, fd);
            int nextblock = n_info * sizeof(struct info_block) + 2 * sizeof(int);
            my_fwrite(&nextblock, sizeof(int), 1, fd);
            SKIP;
        }
        blksize = n_info * sizeof(struct info_block);
        SKIP;
        my_fwrite(InfoBlock, sizeof(struct info_block), n_info, fd);
        SKIP;
#endif // WRITE_INFO_BLOCK
        myfree(InfoBlock);
    }

#ifdef WRITE_KEY_FILES
    char label[8];
    if (ThisTask == writeTask)
    {
        KeyInfoBlock = (struct info_block *)mymalloc("KeyInfoBlock", sizeof(struct info_block) * 3);

        for (int bnr = 0; bnr < 3; bnr++)
        {
            switch (bnr)
            {
            case 0:
                strncpy(label, "KEY ", 4);
                break;
            case 1:
                strncpy(label, "NKEY", 4);
                break;
            case 2:
                strncpy(label, "OKEY", 4);
                break;
            default:
                ENDRUN_ANY("Undefined block to write to KEY file ...  (blocknr = %d)", blocknr);
            }
            strncpy(KeyInfoBlock[bnr].label, label, 4);

            if (bnr == 0)
            {
                if (BITS_PER_DIMENSION_SAVE_KEYS > 10)
                {
                    strncpy(KeyInfoBlock[bnr].type, "LLONG   ", 8);
                }
                else
                {
                    strncpy(KeyInfoBlock[bnr].type, "LONG    ", 8);
                }
            }
            else
            {
                strncpy(KeyInfoBlock[bnr].type, "LONG    ", 8);
            }
            for (int type = 0; type < 6; type++)
            {
                if (NKeys_file[type] > 0)
                {
                    KeyInfoBlock[bnr].is_present[type] = 1;
                }
                else
                {
                    KeyInfoBlock[bnr].is_present[type] = 0;
                }
            }
            KeyInfoBlock[bnr].ndim = 1;
        }

        if (All.SnapFormat == 2)
        {
            blksize = sizeof(int) + 4 * sizeof(char);
            SKIP_KEY;
            my_fwrite((void *)"INFO", sizeof(char), 4, FdKey);
            int nextblock = 3 * sizeof(struct info_block) + 2 * sizeof(int);
            my_fwrite(&nextblock, sizeof(int), 1, FdKey);
            SKIP_KEY;
        }
        blksize = 3 * sizeof(struct info_block);
        SKIP_KEY;
        my_fwrite(KeyInfoBlock, sizeof(struct info_block), 3, FdKey);
        SKIP_KEY;
    }

    if (npart > 0)
        for (int bnr = 0; bnr < 3; bnr++)
        {
            switch (bnr)
            {
            case 0:
                data_point_key = KeyIndex;
                if (BITS_PER_DIMENSION_SAVE_KEYS > 10)
                {
                    size_of_element = sizeof(peanokey);
                }
                else
                {
                    size_of_element = sizeof(int);
                }
                break;
            case 1:
                data_point_int = NPartPerKey;
                size_of_element = sizeof(int);
                break;
            case 2:
                data_point_int = PartKeyOffset;
                size_of_element = sizeof(int);
                break;
            default:
                ENDRUN_ANY("Undefined block to write to KEY file ... (blocknr = %d)", blocknr);
            }

            VERBOSE(3, "writing block (%c%c%c%c) ... ", KeyInfoBlock[bnr].label[0], KeyInfoBlock[bnr].label[1],
                    KeyInfoBlock[bnr].label[2], KeyInfoBlock[bnr].label[3]);

            if (ThisTask == writeTask)
            {
                strncpy(label, KeyInfoBlock[bnr].label, 4);

                if (All.SnapFormat == 2)
                {
                    blksize = sizeof(int) + 4 * sizeof(char);
                    SKIP_KEY;
                    my_fwrite(label, sizeof(char), 4, FdKey);
                    int nextblock = TotNumKeysFile * size_of_element + 2 * sizeof(int);
                    my_fwrite(&nextblock, sizeof(int), 1, FdKey);
                    SKIP_KEY;
                }
                blksize = TotNumKeysFile * size_of_element;
                SKIP_KEY;
            }

            VERBOSE(3, " ... %d bytes = %u x %d (%g MB) ... ", blksize, TotNumKeysFile, size_of_element,
                    blksize / 1024. / 1024.);

            for (int type = 0; type < 6; type++)
            {
                for (int task = writeTask; task <= lastTask; task++)
                {
                    int local_offset = 0;
                    for (int n = 0; n < type; n++)
                    {
                        local_offset += NKeys[n];
                    }

                    if (task == ThisTask)
                    {
                        n_for_this_task = NKeys[type];

                        for (int p = writeTask; p <= lastTask; p++)
                        {
                            if (p != ThisTask)
                            {
                                MPI_Send(&n_for_this_task, 1, MPI_INT, p, TAG_NFORTHISTASK, MYMPI_COMM_WORLD);
                            }
                        }
                    }
                    else
                    {
                        MPI_Recv(&n_for_this_task, 1, MPI_INT, task, TAG_NFORTHISTASK, MYMPI_COMM_WORLD, &status);
                    }

                    while (n_for_this_task > 0)
                    {
                        int pc = n_for_this_task;

                        if (pc > blockmaxlen)
                        {
                            pc = blockmaxlen;
                        }

                        if (ThisTask == task)
                        {

                            comm_point_int = (int *)CommBuffer;
                            comm_point_key = (peanokey *)CommBuffer;

                            switch (bnr)
                            {
                            case 0:
                                for (int n = 0; n < pc; n++)
                                {
                                    if (BITS_PER_DIMENSION_SAVE_KEYS > 10)
                                    {
                                        *comm_point_key++ = data_point_key[local_offset++];
                                    }
                                    else
                                    {
                                        *comm_point_int++ = (int)data_point_key[local_offset++];
                                    }
                                }
                                break;
                            case 1:
                                for (int n = 0; n < pc; n++)
                                {
                                    *comm_point_int++ = data_point_int[local_offset++];
                                }
                                break;
                            case 2:
                                for (int n = 0; n < pc; n++)
                                {
                                    *comm_point_int++ = data_point_int[local_offset++] + write_offset[type];
                                }
                                break;
                            }
                        }

                        if (ThisTask == writeTask && task != writeTask)
                        {
                            MPI_Recv(CommBuffer, size_of_element * pc, MPI_BYTE, task, TAG_PDATA, MYMPI_COMM_WORLD,
                                     &status);
                        }

                        if (ThisTask != writeTask && task == ThisTask)
                        {
                            MPI_Ssend(CommBuffer, size_of_element * pc, MPI_BYTE, writeTask, TAG_PDATA,
                                      MYMPI_COMM_WORLD);
                        }

                        if (ThisTask == writeTask)
                        {
                            my_fwrite(CommBuffer, size_of_element, pc, FdKey);
                        }

                        n_for_this_task -= pc;
                    }
                }
            }
            if (ThisTask == writeTask)
            {
                SKIP_KEY;
            }
        }

    if (ThisTask == writeTask)
    {
        myfree(KeyInfoBlock);
        fclose(FdKey);
    }
#endif // WRITE_KEY_FILES

    if (ThisTask == writeTask)
    {
        if (All.SnapFormat == 3)
        {
#ifdef HAVE_HDF5
            for (int type = 5; type >= 0; type--)
            {
                if (header.npart[type] > 0)
                {
                    H5Gclose(hdf5_grp[type]);
                }
            }
            H5Gclose(hdf5_headergrp);
            H5Fclose(hdf5_file);
#endif // HAVE_HDF5
#ifdef LT_SEvDbg
            fclose(fd_dbg);
#endif // LT_SEvDbg
#ifdef LT_TRACK_CONTRIBUTES
            if (FdTrck != 0x0)
                fclose(FdTrck);
#endif // LT_TRACK_CONTRIBUTES
#ifdef LT_SMOOTH_Z
            if (FdZsmooth != 0x0)
            {
                fclose(FdZsmooth);
            }
#endif // LT_SMOOTH_Z
#ifdef GM_MUPPI
            if (FdMuppi != 0x0)
            {
                fclose(FdMuppi);
            }
#endif // GM_MUPPI
        }
        else
        {
            fclose(fd);
        }
#ifdef SUBFIND_RESHUFFLE_AND_POTENTIAL
        fclose(fd_pot);
#endif // SUBFIND_RESHUFFLE_AND_POTENTIAL
    }
}

#ifdef WRITE_KEY_FILES
/**
 * @brief Writes key index data to a file and handles MPI communication for parallel processing.
 *
 * @param num Snapshot number used in the output file name.
 * @param filenr File number associated with the keys.
 */
void write_key_index_file(int num, int filenr)
{
    int MaxKeyData = 0;
    unsigned int TotNumKeys = 0;
    int icount1 = 0, n = 0, lend = 0;
    int icount2 = 1;

    // Calculate the total number of keys
    for (int i = 0; i < 6; i++)
    {
        TotNumKeys += NKeys[i];
    }

    // Allocate memory for KeyFileList and MyKeyData
    KeyFileList = (struct key_file_list *)mymalloc("MyKeyData", 1000 * sizeof(struct key_file_list));
    MyKeyData = (struct key_file_index *)mymalloc("MyKeyData", TotNumKeys * sizeof(struct key_file_index));

    // Populate MyKeyData with key and filenr values
    for (int i = 0; i < TotNumKeys; i++)
    {
        MyKeyData[i].key = KeyIndex[i];
        MyKeyData[i].filenr = filenr;
    }
    // Sort MyKeyData based on key values
    parallel_sort(MyKeyData, TotNumKeys, sizeof(struct key_file_index), key_compare);

    // Generate KeyFileList based on MyKeyData
    do
    {
        if (MyKeyData[icount1].filenr != MyKeyData[icount2].filenr)
        {
            KeyFileList[n].low_list = MyKeyData[icount1].key;
            KeyFileList[n].high_list = MyKeyData[icount2 - 1].key;
            KeyFileList[n].file_list = MyKeyData[icount1].filenr;
            n++;
            icount1 = icount2;
            icount2++;
        }
        else
        {
            icount2++;
        }
        if (icount2 >= TotNumKeys)
        {
            lend = 1;
        }
    } while (lend == 0);

    KeyFileList[n].low_list = MyKeyData[icount1].key;
    KeyFileList[n].high_list = MyKeyData[icount2 - 1].key;
    KeyFileList[n].file_list = MyKeyData[icount1].filenr;
    n++;

    // Free MyKeyData
    myfree(MyKeyData);

    // Perform MPI operations
    MPI_Allreduce(&n, &MaxKeyData, 1, MPI_INT, MPI_SUM, MYMPI_COMM_WORLD);
    KeyFileListAll = (struct key_file_list *)mymalloc("MyKeyDataAll", MaxKeyData * sizeof(struct key_file_list));

    int *count = (int *)mymalloc("count", NTask * sizeof(int));
    MPI_Allgather(&n, 1, MPI_INT, count, 1, MPI_INT, MYMPI_COMM_WORLD);

    for (int task = 0, j = 0; task < NTask; task++)
    {
        if (ThisTask == 0 && task != 0)
        {
            MPI_Recv(KeyFileList, count[task] * sizeof(struct key_file_list), MPI_BYTE, task, TAG_WRT_OFF,
                     MYMPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }

        if (ThisTask != 0 && task == ThisTask)
        {
            MPI_Ssend(KeyFileList, count[task] * sizeof(struct key_file_list), MPI_BYTE, 0, TAG_WRT_OFF,
                      MYMPI_COMM_WORLD);
        }

        if (ThisTask == 0)
        {
            int i = 0;
            if (task > 0 && KeyFileListAll[j - 1].file_list == KeyFileList[i].file_list)
            {
                KeyFileListAll[j - 1].high_list = KeyFileList[i].high_list;
                i++;
            }

            for (; i < count[task]; i++)
            {
                KeyFileListAll[j].low_list = KeyFileList[i].low_list;
                KeyFileListAll[j].high_list = KeyFileList[i].high_list;
                KeyFileListAll[j].file_list = KeyFileList[i].file_list;
                j++;
            }

            TotNumKeys = j;
        }
    }

    // Allocate memory for outbuffer
    void *outbuffer = mymalloc("outbuffer", MaxKeyData * sizeof(unsigned long long));

    // Assign keylist and filelist pointers to outbuffer
    unsigned long long *keylist = (unsigned long long *)outbuffer;
    int *filelist = (int *)outbuffer;

    if (ThisTask == 0)
    {
        // Generate the output key index file name
        char buf_key[300];

#ifdef LONG_OUTPUT_NUMBERS
        if (All.NumFilesPerSnapshot > 1)
        {
            sprintf(buf_key, "%s/snapdir_%04d/%s_%04d.key.index", All.OutputDir, num, All.SnapshotFileBase, num);
        }
        else
        {
            sprintf(buf_key, "%s%s_%04d.key.index", All.OutputDir, All.SnapshotFileBase, num);
        }
#else // LONG_OUTPUT_NUMBERS
        if (All.NumFilesPerSnapshot > 1)
        {
            sprintf(buf_key, "%s/snapdir_%03d/%s_%03d.key.index", All.OutputDir, num, All.SnapshotFileBase, num);
        }
        else
        {
            sprintf(buf_key, "%s%s_%03d.key.index", All.OutputDir, All.SnapshotFileBase, num);
        }
#endif // LONG_OUTPUT_NUMBERS

        // Open the output file
        FILE *FdKey = fopen(buf_key, "w");

        // Sort KeyFileListAll based on low_list values
        qsort(KeyFileListAll, TotNumKeys, sizeof(struct key_file_list), key_list_compare);

        // Write the total number of keys to the file
        my_fwrite(&TotNumKeys, sizeof(int), 1, FdKey);

        // Populate keylist with low_list values and write to file
        for (int i = 0; i < TotNumKeys; i++)
        {
            keylist[i] = (unsigned long long)KeyFileListAll[i].low_list;
        }
        my_fwrite(outbuffer, sizeof(peanokey), TotNumKeys, FdKey);

        // Populate keylist with high_list values and write to file
        for (int i = 0; i < TotNumKeys; i++)
        {
            keylist[i] = (unsigned long long)KeyFileListAll[i].high_list;
        }
        my_fwrite(outbuffer, sizeof(peanokey), TotNumKeys, FdKey);

        // Populate filelist with file_list values and write to file
        for (int i = 0; i < TotNumKeys; i++)
        {
            filelist[i] = (int)KeyFileListAll[i].file_list;
        }
        my_fwrite(outbuffer, sizeof(int), TotNumKeys, FdKey);

        // Close the output file
        fclose(FdKey);
    }

    // Free allocated memory
    myfree(outbuffer);
    myfree(count);
    myfree(KeyFileListAll);
    myfree(KeyFileList);
}

/**
 * @brief Compares two `key_file_index` elements based on their `key` values.
 *
 * This function compares two elements of type `key_file_index` by their `key` values, typically used for sorting or
 * ordering. It returns an integer based on the comparison of the `key` values of the two elements.
 *
 * @param a Pointer to the first `key_file_index` element to compare.
 * @param b Pointer to the second `key_file_index` element to compare.
 *
 * @return -1 if the `key` value of the first element is less than the `key` value of the second element,
 *         +1 if the `key` value of the first element is greater than the `key` value of the second element,
 *         0 if the `key` values of both elements are equal.
 */
int key_compare(const void *a, const void *b)
{
    // Create structs of pointers related to key_file_index
    const struct key_file_index *keyA = (const struct key_file_index *)a;
    const struct key_file_index *keyB = (const struct key_file_index *)b;

    return (keyA->key < keyB->key) ? -1 : (keyA->key > keyB->key);
}

/**
 * @brief Compares two `key_file_list` elements based on their `low_list` values.
 *
 * This function is used to compare two elements of type `key_file_list` by their `low_list` values for sorting or
 * ordering purposes. It returns an integer based on the comparison of the `low_list` values of the two elements.
 *
 * @param a Pointer to the first `key_file_list` element to compare.
 * @param b Pointer to the second `key_file_list` element to compare.
 *
 * @return -1 if the `low_list` value of the first element is less than the `low_list` value of the second element,
 *         +1 if the `low_list` value of the first element is greater than the `low_list` value of the second element,
 *         0 if the `low_list` values of both elements are equal.
 */
int key_list_compare(const void *a, const void *b)
{
    // Create structs of pointers related to key_file_list
    const struct key_file_list *listA = (const struct key_file_list *)a;
    const struct key_file_list *listB = (const struct key_file_list *)b;

    return (listA->low_list < listB->low_list) ? -1 : (listA->low_list > listB->low_list);
}
#endif // WRITE_KEY_FILES

#ifdef HAVE_HDF5
/**
 * @brief Creates and writes an attribute to an HDF5 file.
 *
 * This function creates an attribute in the HDF5 file or group specified by `handle`, with the given name and data
 * type. It writes the provided data to this attribute. The function supports both scalar and array attributes, with
 * dimensions specified by `adim` if provided.
 *
 * @param name Name of the attribute to be created.
 * @param datatype HDF5 data type identifier for the attribute's data.
 * @param data Pointer to the data to be written to the attribute.
 * @param handle The HDF5 file or group identifier where the attribute is to be created.
 * @param dataspace_type Type of dataspace to be used for the attribute (e.g., `H5S_SIMPLE` for simple dataspace).
 * @param adim Optional array specifying the dimensions of the attribute if `dataspace_type` is `H5S_SIMPLE`. If
 * `nullptr`, the attribute is assumed to be scalar.
 */
void attribute(const char *name, hid_t datatype, void *data, hid_t handle, H5S_class_t dataspace_type,
               hsize_t adim[1] = nullptr)
{
    hid_t hdf5_dataspace, hdf5_attribute;
    hdf5_dataspace = H5Screate(dataspace_type);
    if (adim != nullptr)
    {
        H5Sset_extent_simple(hdf5_dataspace, 1, adim, NULL);
    }

    hdf5_attribute = H5Acreate2(handle, name, datatype, hdf5_dataspace, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(hdf5_attribute, datatype, data);
    H5Aclose(hdf5_attribute);
    H5Sclose(hdf5_dataspace);
};

/**
 * @brief Writes header attributes to an HDF5 file.
 *
 * This function writes various attributes from the `header` structure to an HDF5 file using the provided handle.
 *
 * @param handle The HDF5 file identifier or group identifier where the attributes are to be written.
 */
void write_header_attributes_in_hdf5(hid_t handle)
{
    hsize_t adim[1] = {6};
    attribute("NumPart_ThisFile", H5T_NATIVE_INT, header.npart, handle, H5S_SIMPLE, adim);
    attribute("NumPart_Total", H5T_NATIVE_UINT, header.npartTotal, handle, H5S_SIMPLE, adim);
    attribute("NumPart_Total_HighWord", H5T_NATIVE_UINT, header.npartTotalHighWord, handle, H5S_SIMPLE, adim);
    attribute("MassTable", H5T_NATIVE_DOUBLE, header.mass, handle, H5S_SIMPLE, adim);
    attribute("Time", H5T_NATIVE_DOUBLE, &header.time, handle, H5S_SCALAR);
    attribute("Redshift", H5T_NATIVE_DOUBLE, &header.redshift, handle, H5S_SCALAR);
    attribute("BoxSize", H5T_NATIVE_DOUBLE, &header.BoxSize, handle, H5S_SCALAR);
    attribute("NumFilesPerSnapshot", H5T_NATIVE_INT, &header.num_files, handle, H5S_SCALAR);
    attribute("Omega0", H5T_NATIVE_DOUBLE, &header.Omega0, handle, H5S_SCALAR);
    attribute("OmegaLambda", H5T_NATIVE_DOUBLE, &header.OmegaLambda, handle, H5S_SCALAR);
    attribute("HubbleParam", H5T_NATIVE_DOUBLE, &header.HubbleParam, handle, H5S_SCALAR);
    attribute("Flag_Sfr", H5T_NATIVE_INT, &header.flag_sfr, handle, H5S_SCALAR);
    attribute("Flag_Cooling", H5T_NATIVE_INT, &header.flag_cooling, handle, H5S_SCALAR);
    attribute("Flag_StellarAge", H5T_NATIVE_INT, &header.flag_stellarage, handle, H5S_SCALAR);
    attribute("Flag_Metals", H5T_NATIVE_INT, &header.flag_metals, handle, H5S_SCALAR);
    attribute("Flag_Feedback", H5T_NATIVE_INT, &header.flag_feedback, handle, H5S_SCALAR);
    attribute("Flag_DoublePrecision", H5T_NATIVE_INT, &header.flag_doubleprecision, handle, H5S_SCALAR);
    attribute("Flag_IC_Info", H5T_NATIVE_INT, &header.flag_ic_info, handle, H5S_SCALAR);
}
#endif // HAVE_HDF5

/**
 * @brief Writes data to a file stream and handles potential I/O errors.
 *
 * This function wraps around `fwrite` to handle errors and ensure that the correct number of items are written. If the
 * number of bytes to be written is greater than zero, it checks if the number of items written matches the expected
 * count. If not, it reports an error and halts the program. If the number of bytes to write is zero, the function
 * simply returns zero.
 *
 * @param ptr Pointer to the data to be written to the file.
 * @param size Size of each item to be written, in bytes.
 * @param nmemb Number of items to be written.
 * @param stream Pointer to the `FILE` object that specifies the output stream.
 *
 * @return The number of items successfully written. If an error occurs, an appropriate error message is printed, and
 * the program is halted.
 */
size_t my_fwrite(void *ptr, size_t size, size_t nmemb, FILE *stream)
{
    size_t nwritten;

    if (size * nmemb > 0)
    {
        if ((nwritten = fwrite(ptr, size, nmemb, stream)) != nmemb)
        {
            ENDRUN("I/O error (fwrite) on task=%d has occured: %s ", ThisTask, strerror(errno));
        }
    }
    else
    {
        nwritten = 0;
    }
    return nwritten;
}

/**
 * @brief Reads data from a file stream and handles potential I/O errors.
 *
 * This function wraps around `fread` to handle errors and provide verbose error messages. It checks if the number of
 * items read matches the expected count and reports errors if not. If the number of bytes to read is zero, it simply
 * returns zero.
 *
 * @param ptr Pointer to a buffer where the read data will be stored.
 * @param size Size of each item to be read, in bytes.
 * @param nmemb Number of items to be read.
 * @param stream Pointer to the `FILE` object that specifies the input stream.
 *
 * @return The number of items successfully read. If an error occurs, an appropriate error message is printed, and the
 * program is halted.
 */
size_t my_fread_impl(void *ptr, size_t size, size_t nmemb, FILE *stream, const char *caller_func,
                     const char *caller_file, int caller_line)
{
    // Check if number of bytes to be read is zero
    if (size * nmemb == 0)
    {
        return 0;
    }

    // Read file
    size_t nread = fread(ptr, size, nmemb, stream);
    // Check if the number of items read is different to the expected count
    if (nread != nmemb)
    {
        if (feof(stream))
        {
            ENDRUN_ANY(
                "I/O error (fread) on task=%d has occured: end of file.\nCalled from: %s in file %s at line %d\n",
                ThisTask, caller_func, caller_file, caller_line);
        }
        else
        {
            ENDRUN_ANY("I/O error (fread) on task=%d has occured: %s \nCalled from: %s in file %s at line %d\n",
                       ThisTask, strerror(errno), caller_func, caller_file, caller_line);
        }
    }
    return nread;
}

#if defined(ORDER_SNAPSHOTS_BY_ID) || defined(SUBFIND_READ_FOF) || defined(SUBFIND_RESHUFFLE_CATALOGUE)
/**
 * @brief Compares two `particle_data` structures based on their ID field.
 *
 * This function is used for sorting or ordering `particle_data` structures by their ID field.
 * It returns a comparison result based on the ID values of the two `particle_data` elements.
 *
 * @param a Pointer to the first `particle_data` structure to compare.
 * @param b Pointer to the second `particle_data` structure to compare.
 *
 * @return -1 if the ID of the first element is smaller than the ID of the second element,
 *         +1 if the ID of the first element is larger,
 *         0 if both IDs are equal.
 */
int io_compare_P_ID(const void *a, const void *b)
{
    // Cast the input pointers to a data structure type
    const struct particle_data *particle_a = (const struct particle_data *)a;
    const struct particle_data *particle_b = (const struct particle_data *)b;

    // Compare the IDs
    if (particle_a->ID < particle_b->ID)
    {
        return -1;
    }
    else if (particle_a->ID > particle_b->ID)
    {
        return +1;
    }
    return 0;
}

/**
 * @brief Compares two `particle_data` structures based on their Group Number (GrNr) and Subgroup Number (SubNr) fields.
 *
 * This function is used for sorting or ordering `particle_data` structures. It first compares the Group Numbers (GrNr)
 * of the two elements. If the Group Numbers are equal, it then compares the Subgroup Numbers (SubNr).
 *
 * @param a Pointer to the first `particle_data` structure to compare.
 * @param b Pointer to the second `particle_data` structure to compare.
 *
 * @return -1 if the Group Number (GrNr) of the first element is smaller than that of the second element,
 *         +1 if the Group Number (GrNr) of the first element is larger,
 *         0 if both Group Numbers (GrNr) are equal and the Subgroup Number (SubNr) of the first element is smaller,
 *         +1 if the Subgroup Number (SubNr) of the first element is larger,
 *         or 0 if both Group Numbers and Subgroup Numbers are equal.
 */
int io_compare_P_GrNr_SubNr(const void *a, const void *b)
{
    // Cast the input pointers to the data structure type
    const struct particle_data *particle_a = (const struct particle_data *)a;
    const struct particle_data *particle_b = (const struct particle_data *)b;

    // Compare the GrNr
    if (particle_a->GrNr < particle_b->GrNr)
    {
        return -1;
    }
    else if (particle_a->GrNr > particle_b->GrNr)
    {
        return +1;
    }

    // If equal GrNr, compare the IDs
    if (particle_a->SubNr < particle_b->SubNr)
    {
        return -1;
    }
    else if (particle_a->SubNr > particle_b->SubNr)
    {
        return +1;
    }

    return 0;
}

/**
 * @brief Compares two particles based on their group number (GrNr) and ID attributes.
 *
 * This function is designed to be used as a comparison function in sorting algorithms, such as `qsort`. It compares two
 * particles based on their `GrNr` (group number) first, and then by their `ID` if the `GrNr` values are equal.
 *
 * The function performs the following comparisons:
 * - If `GrNr` of the first particle is less than the `GrNr` of the second particle, the function returns -1.
 * - If `GrNr` of the first particle is greater than the `GrNr` of the second particle, the function returns 1.
 * - If the `GrNr` values are equal, the function compares the `ID` values:
 *   - If the `ID` of the first particle is less than the `ID` of the second particle, it returns -1.
 *   - If the `ID` of the first particle is greater than the `ID` of the second particle, it returns 1.
 *   - If both `GrNr` and `ID` are equal, the function returns 0.
 *
 * @param a Pointer to the first particle to compare.
 * @param b Pointer to the second particle to compare.
 * @return int Returns -1, 0, or 1 based on the comparison result.
 */
int io_compare_P_GrNr_ID(const void *a, const void *b)
{
    // Cast the input pointers to the data structure type
    const struct particle_data *particle_a = (const struct particle_data *)a;
    const struct particle_data *particle_b = (const struct particle_data *)b;

    // Compare the GrNr
    if (particle_a->GrNr < particle_b->GrNr)
    {
        return -1;
    }

    if (particle_a->GrNr > particle_b->GrNr)
    {
        return +1;
    }

    // If equal GrNr, compare the IDs
    if (particle_a->ID < particle_b->ID)
    {
        return -1;
    }

    if (particle_a->ID > particle_b->ID)
    {
        return +1;
    }

    return 0;
}
#endif // if defined(ORDER_SNAPSHOTS_BY_ID) || defined(SUBFIND_READ_FOF) || defined(SUBFIND_RESHUFFLE_CATALOGUE)

#ifdef LT_SEv_INFO_DETAILS
/**
 * @brief Writes data related to particles of type 4 to separate files named "IDZ.datX", where X represents the task
 * number.
 *
 * This function outputs the particle IDs, masses, and metallicities for all particles of type 4 to a binary file.
 * The output is structured as follows:
 * - The file is named "IDZ.datX", where `X` is the MPI task number (`ThisTask`).
 * - The first entry in the file is the total number of particles of type 4 across all tasks (`ntot_type_all[4]`).
 * - For each particle of type 4, the function writes the particle ID, mass, and metallicity to the file.
 *
 * @return void
 */
void write_IDZ(void)
{
    char buf[500];
    FILE *myFile;
    int totn_written = 0;

#ifdef LONG_OUTPUT_NUMBERS
    sprintf(buf, "%s%s%04d", All.OutputDir, "IDZ.dat", ThisTask);
#else // LONG_OUTPUT_NUMBERS
    sprintf(buf, "%s%s%03d", All.OutputDir, "IDZ.dat", ThisTask);
#endif // LONG_OUTPUT_NUMBERS

    for (int j = 0; j < NTask; j++)
    {
        if (ThisTask == j && n_type[4] > 0)
        {
            if ((myFile = fopen(buf, "wb")) == 0x0)
            {
                ENDRUN("Error in opening file '%s' ", buf);
            }
            if (totn_written == 0)
            {
                fwrite(&ntot_type_all[4], sizeof(long long), 1, myFile);
                totn_written = 1;
            }
            for (unsigned long long int i = 0; i < NumPart; i++)
            {
                if (P[i].Type == 4)
                {
                    float myZ = (float)get_metallicity(i, -1);
#ifndef LONGIDS
                    fwrite(&P[i].ID, sizeof(int), 1, myFile);
#else // LONGIDS
                    fwrite(&P[i].ID, sizeof(long long), 1, myFile);
#endif // LONGIDS
                    fwrite(&MetP[P[i].pt.MetID].iMass, sizeof(float), 1, myFile);
                    fwrite(&myZ, sizeof(float), 1, myFile);
                }
            }
            // close file
            fclose(myFile);
        }
        MPI_Barrier(MYMPI_COMM_WORLD);
    }
    return;
}
#endif // LT_SEv_INFO_DETAILS

#if ((defined(LT_SMOOTH_Z) && !defined(LT_SMOOTH_ALLMETALS)) || defined(LT_METAL_COOLING)) && defined(LT_LOG_SMOOTH)
/**
 * @brief Calculates and writes data related to the metallicity of particles to output files.
 *
 * This function processes particle data to compute properties related to metallicity,
 * temperature, and cooling rates, then writes this data to output files.
 *
 * @param num An integer used in naming the output file to distinguish different runs or datasets.
 * @return void This function does not return a value.
 */
void Spy_Z(int num)
{
    unsigned int Ndone, *Ndone_all;
    double a3inv;
    float *buffer;

#define BUNCH 500000

    FILE *file;
    char fname[500];
    char head[1000];

    ignore_failure_in_convert_u = 1;

    if (All.ComovingIntegrationOn)
    {
        a3inv = 1 / (All.Time * All.Time * All.Time);
    }
    else
    {
        a3inv = 1;
    }

    XH = HYDROGEN_MASSFRACTION;
    yhelium = (1 - XH) / (4 * XH);

    int nwrite = (NTask / All.NumFilesWrittenInParallel) + (NTask % All.NumFilesWrittenInParallel);

    if ((buffer = (float *)malloc(BUNCH * sizeof(float))) != NULL) // Allocate memory for the buffer
    {
        for (int k = 0; k < nwrite; k++)
        {
            int TaskStart = k * All.NumFilesWrittenInParallel;
            int TaskStop = (k + 1) * All.NumFilesWrittenInParallel;
            if (TaskStop > NTask)
            {
                TaskStop = NTask;
            }

            if (ThisTask >= TaskStart && ThisTask < TaskStop)
            {
                double Ls, Ls_a, Ls_b, Lt, L0, Zs, Zt, metal_mass;
                Ndone = 0;
                for (int i = 0; i < NumPart; i++)
                {
                    if (P[i].Type == 0 && SphP[i].a2.Density > 0)
                    {
                        metal_mass = get_metalmass(SphP[i].Metals);
#ifndef LT_SMOOTH_Z
                        if (metal_mass > 0)
                        {
                            Ndone++;
                        }
#else // LT_SMOOTH_Z
                        if ((metal_mass > 0) || (SphP[i].Zsmooth > 0))
                        {
                            Ndone++;
                        }
#endif // LT_SMOOTH_Z
                    }
                }

                if (Ndone > 0)
                {
                    continue;
                }

                sprintf(fname, "zsmooth.%d.%d.txt", num, ThisTask);
                if ((file = fopen(fname, "w")) == NULL)
                {
                    free(buffer);
                    ignore_failure_in_convert_u = 0;
                    return;
                }

                sprintf(head, "temp dens Z zeroZ_cool ");
                int ndata = 4;
#ifdef LT_METAL_COOLING
                sprintf(&head[strlen(head)], "Zcool ");
                ndata++;
#endif // LT_METAL_COOLING

#ifdef LT_SMOOTH_Z
                sprintf(&head[strlen(head)], "smoothZ ");
                ndata++;
#ifdef LT_SMOOTH_SIZE
                sprintf(&head[strlen(head)], "sZ_Nngb ");
                ndata++;
#endif // LT_SMOOTH_SIZE
#ifdef LT_METAL_COOLING
                sprintf(&head[strlen(head)], "sZ_cool ");
                ndata++;
#endif // LT_METAL_COOLING
#endif // LT_SMOOTH_Z
                int i = strlen(head);
                fwrite(&i, sizeof(int), 1, file);
                fprintf(file, "%s", head);

                int b = 0;
                for (int i = 0; i < NumPart; i++)
                {
                    if (P[i].Type == 0 && SphP[i].a2.Density > 0)
                    {
                        metal_mass = get_metalmass(SphP[i].Metals);
#ifndef LT_SMOOTH_Z
                        if (metal_mass == 0)
                        {
                            continue;
                        }
#else // LT_SMOOTH_Z
                        if ((metal_mass == 0) && (SphP[i].Zsmooth == 0))
                        {
                            continue;
                        }
#endif // LT_SMOOTH_Z

                        double Ne = (double)SphP[i].elec;

                        double mu = (1 + 4 * yhelium) / (1 + yhelium + SphP[i].elec);

                        double u = SphP[i].Entropy / GAMMA_MINUS1 * pow(SphP[i].a2.Density * a3inv, GAMMA_MINUS1) *
                                   All.UnitPressure_in_cgs / All.UnitDensity_in_cgs;
                        double rho =
                            SphP[i].a2.Density * a3inv * All.UnitDensity_in_cgs * All.HubbleParam * All.HubbleParam;

                        double T = convert_u_to_tempSTD(u, rho, &Ne);

                        if ((Zt = get_metallicity(i, -1)) / 0.02 < 1e-8)
                        {
                            Zt = 1.77e-3 * 1e-8;
                        }
#ifdef LT_SMOOTH_Z
                        Zs = SphP[i].Zsmooth;
#endif // LT_SMOOTH_Z

#ifdef LT_METAL_COOLING
                        Lt = CoolingRateFromU(u, rho, &Ne, get_metallicity_solarunits(get_metallicity(i, Iron)));
#endif // LT_METAL_COOLING
#ifdef LT_SMOOTH_Z
                        if (metal_mass > 0)
                        {
                            Ls = CoolingRateFromU(u, rho, &Ne,
                                                  get_metallicity_solarunits(Zs * SphP[i].Metals[Iron] / metal_mass));
                        }
                        else
                        {
                            Ls = Ls_a = Ls_b = 0;
                        }
#endif // LT_SMOOTH_Z
                        L0 = CoolingRateFromU(u, rho, &Ne, NO_METAL);

                        /*
                           Ls = CoolingRateGetMetalLambda(T, get_metallicity_solarunits(SphP[i].Zsmooth));
                           Lt = GetMetalLambda(T, get_metallicity(i, -1));
                         */

                        buffer[b++] = (float)T;
                        buffer[b++] = (float)SphP[i].a2.Density * a3inv / SFs[0].PhysDensThresh[0];
                        buffer[b++] = (float)Zt;
                        buffer[b++] = (float)L0;
#ifdef LT_METAL_COOLING
                        buffer[b++] = (float)Lt;
#endif // LT_METAL_COOLING
#ifdef LT_SMOOTH_Z
                        buffer[b++] = (float)Zs;
#ifdef LT_SMOOTH_SIZE
                        buffer[b++] = (float)SphP[i].SmoothNgb;
#endif // LT_SMOOTH_SIZE
#ifdef LT_METAL_COOLING
                        buffer[b++] = (float)Ls;
#endif // LT_METAL_COOLING
#endif // LT_SMOOTH_Z

                        if (b > BUNCH - ndata) // If the buffer is full, write the data to the file
                        {
                            fwrite(buffer, sizeof(float), b, file);
                            b = 0;
                        }
                    }
                }

                if (b > 0) // Write remaining data in the buffer to the file
                {
                    fwrite(buffer, sizeof(float), b, file);
                    b = 0;
                }
                fclose(file); // Close the file
            }
            MPI_Barrier(MYMPI_COMM_WORLD); // Wait for all tasks to synchronize
        }
    }

    free(buffer);
    if (ThisTask == 0)
    {
        Ndone_all = (unsigned int *)calloc(NTask, sizeof(unsigned));
    }
    MPI_Barrier(MYMPI_COMM_WORLD);

    MPI_Gather(&Ndone, 1, MPI_INT, Ndone_all, 1, MPI_INT, 0, MYMPI_COMM_WORLD);

    if (ThisTask == 0)
    {
        unsigned long long int NdoneTot = Ndone;
        for (int i = 1; i < NTask; i++)
        {
            NdoneTot += Ndone_all[i];
        }
        free(Ndone_all);
        VERBOSE(3, "done for %llu particles ", NdoneTot);
    }

    ignore_failure_in_convert_u = 0;
    return;
}
#endif // if ( (defined(LT_SMOOTH_Z) && !defined(LT_SMOOTH_ALLMETALS)) || defined(LT_METAL_COOLING)) &&
       // defined(LT_LOG_SMOOTH)
