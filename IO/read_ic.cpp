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
#include <string.h>

#include <iostream>

#include "../CodeBase/allvars.hpp"
#include "../CodeBase/proto.hpp"
#include "io_matrix.hpp"

#ifdef GM_MUPPI
#include "../CoolingSfr/Muppi/muppi.h"
#endif // GM_MUPPI

int swap_file = 8;

#ifdef LT_STELLAREVOLUTION
double time_age, this_age;
int Zs_present = 0, ti_step, IMFi;

#ifdef LT_ZAGE
int ZAge_present = 0;
#endif // LT_ZAGE
#ifdef LT_ZAGE_LLV
int ZAge_llv_present = 0;
#endif // LT_ZAGE_LLV
#endif // LT_STELLAREVOLUTION

int count = 0;

/**
 * @brief This function reads the header of the IC file.
 *
 * This function reads initial conditions that are in the default file format
 * of Gadget, i.e. snapshot files can be used as input files.  However, when a
 * snapshot file is used as input, not all the information in the header is
 * used: THE STARTING TIME NEEDS TO BE SET IN THE PARAMETERFILE.
 * Alternatively, the code can be started with restartflag==2, then snapshots
 * from the code can be used as initial conditions-files without having to
 * change the parameterfile.  For gas particles, only the internal energy is
 * read, the density and mean molecular weight will be recomputed by the code.
 * When InitGasTemp>0 is given, the gas temperature will be initialzed to this
 * value assuming a mean colecular weight either corresponding to complete
 * neutrality, or full ionization.
 *
 * @param fname the filename of the IC file
 */
void read_ic(char *fname)
{
    int filenr, masterTask, lastTask, groupMaster;
    char buf[500];

    TIMER_PUSH(1, "READIC");

#ifdef RESCALEVINI
    if (RestartFlag == 0)
    {
        VERBOSE(2, stdout, "\nRescaling v_ini !  ");
    }
#endif // RESCALEVINI

    NumPart = 0;
    N_gas = 0;
    All.TotNumPart = 0;
    N_stars = 0;
    N_BHs = 0;

    int num_files = find_files(fname);
    int rest_files = num_files;

    VERBOSE(2, "num_files = %i ", num_files);

    while (rest_files > NTask)
    {
        sprintf(buf, "%s.%d", fname, ThisTask + (rest_files - NTask));
        if (All.ICFormat == 3)
        {
            sprintf(buf, "%s.%d.hdf5", fname, ThisTask + (rest_files - NTask));
        }

        int ngroups = NTask / All.NumFilesWrittenInParallel;
        if ((NTask % All.NumFilesWrittenInParallel))
        {
            ngroups++;
        }
        groupMaster = (ThisTask / ngroups) * ngroups;

        for (int gr = 0; gr < ngroups; gr++)
        {
            if (ThisTask == (groupMaster + gr)) /* ok, it's this processor's turn */
            {
                read_file(buf, ThisTask, ThisTask);
            }
            MPI_Barrier(MYMPI_COMM_WORLD);
        }
        rest_files -= NTask;
    }

    if (rest_files > 0)
    {
        distribute_file(rest_files, 0, 0, NTask - 1, &filenr, &masterTask, &lastTask);

        if (num_files > 1)
        {
            sprintf(buf, "%s.%d", fname, filenr);
            if (All.ICFormat == 3)
            {
                sprintf(buf, "%s.%d.hdf5", fname, filenr);
            }
        }
        else
        {
            sprintf(buf, "%s", fname);
            if (All.ICFormat == 3)
            {
                sprintf(buf, "%s.hdf5", fname);
            }
        }

        int ngroups = rest_files / All.NumFilesWrittenInParallel;
        if ((rest_files % All.NumFilesWrittenInParallel))
        {
            ngroups++;
        }

        for (int gr = 0; gr < ngroups; gr++)
        {
            if ((filenr / num_files) == gr) /* ok, it's this processor's turn */
            {
                read_file(buf, masterTask, lastTask);
            }
            MPI_Barrier(MYMPI_COMM_WORLD);
        }
    }

    myfree(CommBuffer);

    // Re arrange particles (e.g. bring gas to the front)
    // First step: Find the last gas partilce
    int index_gas_to_be = 0;
    while (index_gas_to_be < N_gas)
    {
        if (P[index_gas_to_be].Type != 0)
        {
            break;
        }
        index_gas_to_be++;
    }
    // Second step: Find the next gas particle which has to be moved
    int index_gas_to_move = index_gas_to_be;
    while (index_gas_to_move < NumPart)
    {
        if (P[index_gas_to_move].Type == 0)
        {
            break;
        }
        index_gas_to_move++;
    }

    struct particle_data psave;

    // Third step: Move all gas particles tio fromt
    while (index_gas_to_be < N_gas && index_gas_to_move < NumPart)
    {
        // repair pointers for extra data for stars and BHs
#ifdef LT_STELLAREVOLUTION
        if (P[index_gas_to_be].Type == 4)
        {
            MetP[P[index_gas_to_be].pt.MetID].PID = index_gas_to_move;
        }
#endif // LT_STELLAREVOLUTION
#ifdef BLACK_HOLES
        if (P[index_gas_to_be].Type == 5)
        {
            BHP[P[index_gas_to_be].pt.BHID].PID = index_gas_to_move;
        }
#endif // BLACK_HOLES
       // swap particles
        psave = P[index_gas_to_be];
        P[index_gas_to_be] = P[index_gas_to_move];
        P[index_gas_to_move] = psave;

        // find next free spot for gas particles
        while (index_gas_to_be < N_gas)
        {
            if (P[index_gas_to_be].Type != 0)
            {
                break;
            }
            index_gas_to_be++;
        }
        // find next gas particle to be move
        while (index_gas_to_move < NumPart)
        {
            if (P[index_gas_to_move].Type == 0)
            {
                break;
            }
            index_gas_to_move++;
        }
    }

    // here we do a sanity check if there unexpected gas particles left
    while (index_gas_to_move < NumPart)
    {
        if (P[index_gas_to_move].Type == 0)
        {
            VERBOSE_ALL(0, "Task %d: SOMETHING WRONG ! Seems to be gas at %d, N_gas=%d, N_tot=%d, type=%d count=%d ",
                        ThisTask, index_gas_to_move, N_gas, NumPart, P[index_gas_to_move].Type, count);
            for (int i = 0; i < N_gas; i++)
            {
                ENDRUN_IF(P[i].Type != 0, "Task %d: EVEN MORE WRONG ! Seems to be a non gas at %d, N_gas=%d type=%d  ",
                          ThisTask, i, N_gas, P[i].Type);
            }
            ENDRUN("Error: unexpected gas particles left.");
        }
        index_gas_to_move++;
    }

    if (header.flag_ic_info != FLAG_SECOND_ORDER_ICS)
    {
        /* this makes sure that masses are initialized in the case that the mass-block
           is empty for this particle type */
        for (int i = 0; i < NumPart; i++)
        {
            if (All.MassTable[P[i].Type] != 0)
            {
                P[i].Mass = All.MassTable[P[i].Type];
            }
        }
    }

#ifdef GENERATE_GAS_IN_ICS
    int count = 0;

    if (RestartFlag == 0)
    {
        header.flag_entropy_instead_u = 0;

        check_particles();

        for (int i = 0; i < NumPart; i++)
        {
            if (P[i].Type == 1)
            {
                count++;
            }

            ENDRUN_IF(
                P[i].Type == 0,
                "Task %d: ICs already contain gas particles but flag GENERATE_GAS_IN_ICS is set. We better stop. ",
                ThisTask);
        }

        if (count != NumPart)
        {
            VERBOSE_ALL(2, "Task=%d not only type 1 partcles %d/%d !! ", ThisTask, count, NumPart);
        }

        ENDRUN_IF(NumPart + count > All.MaxPart, "Task=%d ends up getting more particles (%d) than allowed (%d) ",
                  ThisTask, NumPart + count, All.MaxPart);

        ENDRUN_IF(N_gas + count > All.MaxPartSph, "Task=%d ends up getting more SPH particles (%d) than allowed (%d) ",
                  ThisTask, N_gas + count, All.MaxPartSph);

        double fac = All.OmegaBaryon / All.Omega0;
        double rho = All.Omega0 * 3 * All.Hubble * All.Hubble / (8 * M_PI * All.GravityConstantInternal);

        for (int i = 0; i < count; i++)
        {
            P[i + count] = P[i];
            P[i + count].ID += 300000000000;
            P[i].Type = 0;

            double d = pow(P[i].Mass / rho, 1.0 / 3);
            double a = 0.5 * All.OmegaBaryon / All.Omega0 * d;
            double b = 0.5 * (All.Omega0 - All.OmegaBaryon) / All.Omega0 * d;

            P[i].Mass = All.MassTable[1] * fac;
            P[i + count].Mass = All.MassTable[1] * (1 - fac);
            P[i + count].Pos[0] += a;
            P[i + count].Pos[1] += a;
            P[i + count].Pos[2] += a;
            P[i].Pos[0] -= b;
            P[i].Pos[1] -= b;
            P[i].Pos[2] -= b;
        }

        NumPart += count;
        N_gas += count;

        All.MassTable[0] = 0;
        All.MassTable[1] *= (1 - fac);

#ifdef PEDANTIC_CHECK
        if (ThisTask == 0)
        {
            VERBOSE(2, " Checking Particles after adding gas %d/%d/%d ", NumPart, N_gas, NumPart - N_gas);
            int count_gas = 0, count_dm = 0;
            for (int i = 0; i < NumPart; i++)
            {
                if (P[i].Type == 0 && i >= N_gas)
                {
                    VERBOSE(2, "  Gas paricle at %d >= %d !! ", i, N_gas);
                }
                if (P[i].Type == 0 && P[i].Mass != P[0].Mass)
                {
                    VERBOSE(2, "  Gas mass wrong (%g/%g) !! ", P[i].Mass, P[0].Mass);
                }
                if (P[i].Type == 1 && P[i].Mass != P[N_gas].Mass)
                {
                    VERBOSE(2, "  DM mass wrong (%g/%g) !! ", P[i].Mass, P[N_gas].Mass);
                }
                if (P[i].Type == 0)
                {
                    count_gas++;
                }
                if (P[i].Type == 1)
                {
                    count_dm++;
                }
            }
            VERBOSE(2, " Checking Particles after adding gas %d/%d/%d done ... ", NumPart, count_gas, count_dm);
        }
#endif // PEDANTIC_CHECK
    }
#endif // GENERATE_GAS_IN_ICS

#ifdef BLACK_HOLES
    if (RestartFlag == 0)
    {
        All.MassTable[5] = 0;
    }
#endif // BLACK_HOLES

#ifdef SFR
    if (RestartFlag == 0)
    {
        if (All.MassTable[4] == 0 && All.MassTable[0] > 0)
        {
            All.MassTable[0] = 0;
            All.MassTable[4] = 0;
        }
    }
#endif // SFR

#ifdef CS_MODEL
    /* CECILIA: extra check, to avoid type=1 particles to have different mass */
    double min_mass = 10;
    int n_move = 0;

    if (RestartFlag == 0)
    {
        for (int i = 0; i < NumPart; i++)
        {
            if (P[i].Type == 1)
            {
                if (P[i].Mass < min_mass)
                {
                    min_mass = P[i].Mass;
                }
            }
        }

        for (int i = 0; i < NumPart; i++)
        {
            if (P[i].Type == 1)
            {
                if (P[i].Mass > min_mass)
                {
                    P[i].Type = 2;
                    header.npart[1] -= 1;
                    header.npart[2] += 1;
                    n_move++;
                }
            }
        }
        ENDRUN_IF(n_move > 0, "Moved %d DM particles from type=1 to type=2\n ", n_move);
    }

    /* PETER: Star particles (StarP) need to be linked to particles (P) */
    int n_stars_pointed = 0;
    for (int i = 0; i < NumPart; i++)
    {
        if (P[i].Type == 4)
        {
            P[i].StarID = n_stars_pointed;
            STP(i).PID = i;
            n_stars_pointed++;
        }
    }

    ENDRUN_IF(n_stars_pointed != N_stars, "Read data for %d stars but only found %d type 4 particles\n", N_stars,
              n_stars_pointed);

#endif // CS_MODEL

#ifdef LT_STELLAREVOLUTION
    All.Time_Age = get_age(All.Time);

    /* note: initialization of timings for stellar evolution occurs in init.c */
    for (int i = 0; i < NumPart; i++)
    {
        if (P[i].Type == 0)
        {
            if (!Zs_present)
            {
                //              memset(SphP[i].Metals, 0, sizeof(float) * LT_NMetP);
                SphP[i].Metals[Hel] = P[i].Mass * (1 - HYDROGEN_MASSFRAC);
            }

#ifdef GL_CR_DUST
            if (RestartFlag == 0)
            {
                memset(SphP[i].DustL, 0, sizeof(float) * LT_NMetP);
                memset(SphP[i].DustS, 0, sizeof(float) * LT_NMetP);
            }

            SphP[i].numSnIa = 0.; /* XXXX may be a problem when restarting from snapshots */
            SphP[i].numSnII = 0.;
#endif // GL_CR_DUST
        }
        else if (P[i].Type == 4)
        {
            // MetP[N_star_idx].PID = i;
            // P[i].pt.MetID = N_star_idx;

            if (!Zs_present)
            {
                memset(MPP(i).Metals, 0, sizeof(float) * LT_NMetP);
                MPP(i).Metals[Hel] = P[i].Mass * (1 - HYDROGEN_MASSFRAC);
            }
        }
    }

    if (!Zs_present)
    /* metal array is not present; we initialize Helium to the cosmic fraction */
    {
        VERBOSE(2, "Helium Fraction initialized to the Cosmic Value %8.5g ", 1 - HYDROGEN_MASSFRAC);
    }

#ifdef PEDANTIC_CHECK
    if (ThisTask == 0)
    {
        VERBOSE(2, " Checking Particles after setting metals %d/%d/%d ", NumPart, N_gas, NumPart - N_gas);
        int count_gas = 0, count_dm = 0;
        for (int i = 0; i < NumPart; i++)
        {
            if (P[i].Type == 0 && i >= N_gas)
            {
                VERBOSE(2, "  Gas paricle at %d >= %d !! ", i, N_gas);
            }
            if (P[i].Type == 0 && P[i].Mass != P[0].Mass)
            {
                VERBOSE(2, "  Gas mass wrong (%g/%g) !! ", P[i].Mass, P[0].Mass);
            }
            if (P[i].Type == 1 && P[i].Mass != P[N_gas].Mass)
            {
                VERBOSE(2, "  Gas mass wrong (%g/%g) !! ", P[i].Mass, P[N_gas].Mass);
            }
            if (P[i].Type == 0)
            {
                count_gas++;
            }
            if (P[i].Type == 1)
            {
                count_dm++;
            }
        }
        VERBOSE(2, " Checking Particles after setting metals %d/%d/%d done ... ", NumPart, count_gas, count_dm);
    }
#endif // PEDANTIC_CHECK
#endif // LT_STELLAREVOLUTION

    double u_init = (1.0 / GAMMA_MINUS1) * (BOLTZMANN / PROTONMASS) * DMAX(All.InitGasTemp, 1e-20);
    u_init *= All.UnitMass_in_g / All.UnitEnergy_in_cgs; /* unit conversion */

    double molecular_weight;
    if (All.InitGasTemp > 1.0e4) /* assuming FULL ionization */
    {
        molecular_weight = 4 / (8 - 5 * (1 - HYDROGEN_MASSFRAC));
    }
    else /* assuming NEUTRAL GAS */
    {
        molecular_weight = 4 / (1 + 3 * HYDROGEN_MASSFRAC);
    }

    u_init /= molecular_weight;

    All.InitGasU = u_init;

    if (RestartFlag == 0)
    {
        for (int i = 0; i < N_gas; i++)
        {
            if (SphP[i].Entropy == 0)
            {
                SphP[i].Entropy = All.InitGasU;
            }
        }
    }

    //  for(i = 0; i < N_gas; i++)
    //    SphP[i].Entropy = DMAX(All.MinEgySpec, SphP[i].Entropy);

#ifdef PEDANTIC_CHECK
    if (ThisTask == 0)
    {
        VERBOSE(2, " Checking Particles after setting gas entropy %d/%d/%d ", NumPart, N_gas, NumPart - N_gas);
        int count_gas = 0, count_dm = 0;
        for (int i = 0; i < NumPart; i++)
        {
            if (P[i].Type == 0 && i >= N_gas)
            {
                VERBOSE(2, "  Gas paricle at %d >= %d !! ", i, N_gas);
            }
            if (P[i].Type == 0 && P[i].Mass != P[0].Mass)
            {
                VERBOSE(2, "  Gas mass wrong (%g/%g) !! ", P[i].Mass, P[0].Mass);
            }
            if (P[i].Type == 1 && P[i].Mass != P[N_gas].Mass)
            {
                VERBOSE(2, "  Gas mass wrong (%g/%g) !! ", P[i].Mass, P[N_gas].Mass);
            }
            if (P[i].Type == 0)
            {
                count_gas++;
            }
            if (P[i].Type == 1)
            {
                count_dm++;
            }
        }
        VERBOSE(2, " Checking Particles after setting gas entropy %d/%d/%d done ... ", NumPart, count_gas, count_dm);
    }
#endif // PEDANTIC_CHECK

    MPI_Barrier(MYMPI_COMM_WORLD);

    VERBOSE(2, "reading done. ");
    VERBOSE(2, "Total number of particles :  %llu/%d ", All.TotNumPart, NumPart);
    VERBOSE(2, "Task %d: Total number of particles : %d ", ThisTask, NumPart);
    VERBOSE(2, "Task %d: Total number of Gas part. : %d ", ThisTask, N_gas);
    VERBOSE(2, "Task %d: Total number of Star part.: %d ", ThisTask, N_stars);
    VERBOSE(2, "Task %d: Total number of BH part.  : %d \n", ThisTask, N_BHs);

#ifdef PEDANTIC_CHECK
    if (ThisTask == 0)
    {
        VERBOSE(2, " Checking Particles after reading %d/%d/%d ", NumPart, N_gas, NumPart - N_gas);
        int count_gas = 0, count_dm = 0;
        for (int i = 0; i < NumPart; i++)
        {
            if (P[i].Type == 0 && i >= N_gas)
            {
                VERBOSE(2, "  Gas paricle at %d >= %d !! ", i, N_gas);
            }
            if (P[i].Type == 0 && P[i].Mass != P[0].Mass)
            {
                VERBOSE(2, "  Gas mass wrong (%g/%g) !! ", P[i].Mass, P[0].Mass);
            }
            if (P[i].Type == 1 && P[i].Mass != P[N_gas].Mass)
            {
                VERBOSE(2, "  Gas mass wrong (%g/%g) !! ", P[i].Mass, P[N_gas].Mass);
            }
            if (P[i].Type == 0)
            {
                count_gas++;
            }
            if (P[i].Type == 1)
            {
                count_dm++;
            }
        }
        VERBOSE(2, " Checking Particles after reading %d/%d/%d done ... ", NumPart, count_gas, count_dm);
    }
#endif // PEDANTIC_CHECK

    TIMER_POP(1, "READIC");
}

/**
 * @brief Empty the read buffer.
 *
 * This function reads out the buffer that was filled with particle data.
 *
 * @param blocknr the block number
 * @param offset the offset
 * @param pc the particle count
 * @param type the particle type
 * @param offset_gas the offset for gas particles
 * @param offset_stars the offset for star particles
 * @param offset_bhs the offset for BH particles
 */
void empty_read_buffer(enum iofields blocknr, int offset, int pc, int type, int offset_gas, int offset_stars,
                       int offset_bhs)
{
    MyInputFloat *fp;
    MyIDType *ip;

    int vt, vpb;
    char *cp;

    fp = (MyInputFloat *)CommBuffer;
#if (defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)) || defined(GM_MUPPI)
    float *fp_single = (float *)CommBuffer;
#endif // (defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)) || defined(GM_MUPPI)
    ip = (MyIDType *)CommBuffer;

#ifdef GM_MUPPI
    int *ip_single;
    ip_single = (int *)CommBuffer;
#endif // GM_MUPPI

    if (blocknr != IO_DMHSML && blocknr != IO_DMDENSITY && blocknr != IO_DMVELDISP)
    {
        cp = (char *)CommBuffer;
        vt = get_datatype_in_block(blocknr);
        vpb = get_values_per_blockelement(blocknr);
        if (vt == 2)
        {
            swap_Nbyte(cp, pc * vpb, 8);
        }
        else
        {
#ifdef INPUT_IN_DOUBLEPRECISION
            if (vt == 1)
            {
                swap_Nbyte(cp, pc * vpb, 8);
            }
            else
#endif // INPUT_IN_DOUBLEPRECISION
                swap_Nbyte(cp, pc * vpb, 4);
        }
    }

    switch (blocknr)
    {
        // Note that we use the reading of the postion array to also initialize the type
        // as well as setting the pointers for the extra data structures for stars and BHs
    case IO_POS: /* positions */
        for (int n = 0; n < pc; n++)
        {
            for (int k = 0; k < 3; k++)
            {
                P[offset + n].Pos[k] = *fp++;
            }
        }

#if defined(DS_SHIFT_BOX) && defined(PERIODIC)
        for (int n = 0; n < pc; n++)
        {
            for (int k = 0; k < 3; k++)
            {
                P[offset + n].Pos[k] += All.BoxSize / 2;
            }
        }
#endif // defined(DS_SHIFT_BOX) && defined(PERIODIC)

        for (int n = 0; n < pc; n++)
        {
            P[offset + n].Type = type; /* initialize type here as well */
            if (type == 0)
            {
                count++;
            }

#ifdef LT_STELLAREVOLUTION
            if (P[offset + n].Type == 4) /* initialize pointer to extra informations for stars */
            {
                MetP[offset_stars + n].PID = offset + n;
                P[offset + n].pt.MetID = offset_stars + n;
            }
#endif // LT_STELLAREVOLUTION
#ifdef BLACK_HOLES
            if (P[offset + n].Type == 5) /* initialize pointer to extra informations for BHs */
            {
                BHP[offset_bhs + n].PID = offset + n;
                P[offset + n].pt.BHID = offset_bhs + n;
            }
#endif // BLACK_HOLES
        }
        break;

    case IO_VEL: /* velocities */
        for (int n = 0; n < pc; n++)
        {
            for (int k = 0; k < 3; k++)
#ifdef RESCALEVINI
                /* scaling v to use same IC's for different cosmologies */
                if (RestartFlag == 0)
                {
                    P[offset + n].Vel[k] = (*fp++) * All.VelIniScale;
                }
                else
                {
                    P[offset + n].Vel[k] = *fp++;
                }
#else // RESCALEVINI
                P[offset + n].Vel[k] = *fp++;
#endif // RESCALEVINI
        }
        break;

    case IO_ID: /* particle ID */
        for (int n = 0; n < pc; n++)
        {
            P[offset + n].ID = *ip++;
        }
        break;

    case IO_MASS: /* particle mass */
        for (int n = 0; n < pc; n++)
        {
            P[offset + n].Mass = *fp++;
        }
        break;

    case IO_SECONDORDERMASS:
        for (int n = 0; n < pc; n++)
        {
            P[offset + n].OldAcc =
                P[offset + n].Mass; /* use this to temporarily store the masses in the 2plt IC case */
            P[offset + n].Mass = *fp++;
        }
        break;

    case IO_U: /* temperature */
        for (int n = 0; n < pc; n++)
        {
#ifdef JD_RELAX_CLUSTERS
            SphP[offset_gas + n].U = *fp;
#endif // JD_RELAX_CLUSTERS
            SphP[offset_gas + n].Entropy = *fp++;
        }
        break;

    case IO_RHO: /* density */
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].Density = *fp++;
        }
        break;

    case IO_NE: /* electron abundance */
#if defined(COOLING) || defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].elec = *fp++;
        }
#endif // defined(COOLING) || defined(CHEMISTRY) || defined(UM_CHEMISTRY)
        break;

#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
    case IO_NH: /* neutral hydrogen abundance */
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].HI = *fp++;
        }
        break;

    case IO_HII: /* ionized hydrogen abundance */
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].HII = *fp++;
        }
        break;

    case IO_HeI: /* neutral Helium */
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].HeI = *fp++;
        }
        break;

    case IO_HeII: /* ionized Heluum */
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].HeII = *fp++;
        }
        break;

    case IO_HeIII: /* double ionised Helium */
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].HeIII = *fp++;
        }
        break;

    case IO_H2I: /* H2 molecule */
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].H2I = *fp++;
        }
        break;

    case IO_H2II: /* ionised H2 molecule */
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].H2II = *fp++;
        }
        break;

    case IO_HM: /* H minus */
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].HM = *fp++;
        }
        break;

    case IO_HeHII: /* HeH+ */
#ifdef UM_CHEMISTRY
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].HeHII = *fp++;
        }
#endif // UM_CHEMISTRY
        break;

    case IO_HD: /* HD */
#ifdef UM_CHEMISTRY
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].HD = *fp++;
        }
#endif // UM_CHEMISTRY
        break;

    case IO_DI: /* D */
#ifdef UM_CHEMISTRY
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].DI = *fp++;
        }
#endif // UM_CHEMISTRY
        break;

    case IO_DII: /* D plus */
#ifdef UM_CHEMISTRY
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].DII = *fp++;
        }
#endif // UM_CHEMISTRY
        break;

#else //  defined(CHEMISTRY) || defined(UM_CHEMISTRY)
    case IO_NH: /* neutral hydrogen abundance */
    case IO_HII: /* ionized hydrogen abundance */
    case IO_HeI: /* neutral Helium */
    case IO_HeII: /* ionized Heluum */
    case IO_HeIII: /* double ionised Helium */
    case IO_H2I: /* H2 molecule */
    case IO_H2II: /* ionised H2 molecule */
    case IO_HM: /* H minus */
    case IO_HeHII: /* HeH+ */
    case IO_HD: /* HD */
    case IO_DI: /* D */
    case IO_DII: /* D plus  */
        break;
#endif //  defined(CHEMISTRY) || defined(UM_CHEMISTRY)

    case IO_HSML: /* SPH smoothing length */
        for (int n = 0; n < pc; n++)
        {
            P[offset + n].Hsml = *fp++;
        }
        break;

    case IO_DELAYTIME:
#ifdef WINDS
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].DelayTime = *fp++;
        }
#endif // WINDS
        break;

    case IO_DECOUPLE_TIME_AGN:
#ifdef PB_BH_KIN_FEED_DECOUPLE_WIND
        for (int n = 0; n < pc; n++)
        {
            SphP[offset + n].DecoupleTime_AGN = *fp++;
        }
#endif // PB_BH_KIN_FEED_DECOUPLE_WIND
        break;

    case IO_AGE: /* Age of stars */
#ifdef STELLARAGE
        for (int n = 0; n < pc; n++)
        {
            if (P[offset + n].Type == 4)
            {
                MPP(offset + n).StellarAge = *fp++;
            }
#ifdef BLACK_HOLES
            if (P[offset + n].Type == 5)
            {
                BPP(offset + n).StellarAge = *fp++;
            }
#endif // BLACK_HOLES
        }
#endif // STELLARAGE
        break;

    case IO_Z: /* Gas and star metallicity */
#ifdef METALS
#ifndef CS_MODEL
        for (int n = 0; n < pc; n++)
        {
            P[offset + n].Metallicity = *fp++;
        }
#else // CS_MODEL
        if (type == 4)
        {
            for (int n = 0; n < pc; n++)
            {
                for (int k = 0; k < 12; k++)
                {
                    StarP[N_stars + n].Zm[k] = *fp++;
                }
            }
        }
        else if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                for (int k = 0; k < 12; k++)
                {
                    SphP[offset + n].Zm[k] = *fp++;
                }
            }
        }
        else
        {
            for (int n = 0; n < pc; n++)
            {
                for (int k = 0; k < 12; k++)
                {
                    *fp++;
                }
            }
        }
#endif // CS_MODEL
#endif // METALS
        break;

    case IO_VRMS: /* Turbulence on kernel scale */
#ifdef JD_VTURB
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].Vrms = *fp++;
        }
#endif // JD_VTURB
        break;

    case IO_VBULK:
#ifdef JD_VTURB
        for (int n = 0; n < pc; n++)
        {
            for (int k = 0; k < 3; k++)
            {
                SphP[offset_gas + n].Vbulk[k] = *fp++;
            }
        }
#endif // JD_VTURB
        break;

    case IO_VTAN:
#ifdef JD_DECOMPOSE_VTURB
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].Vtan = *fp++;
        }
#endif // JD_DECOMPOSE_VTURB
        break;

    case IO_VRAD:
#ifdef JD_DECOMPOSE_VTURB
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].Vrad = *fp++;
        }
#endif // JD_DECOMPOSE_VTURB
        break;

    case IO_VDIV:
#ifdef JD_VTURB
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].DivVel = *fp++;
        }
#endif // JD_VTURB
        break;

    case IO_VROT:
#ifdef JD_VTURB
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].CurlVel = *fp++;
        }
#endif // JD_VTURB
        break;

    case IO_TRUENGB:
#ifdef JD_VTURB
        for (int n = 0; n < pc; n++)
        {
            P[offset + n].TrueNGB = *fp++;
        }
#endif // JD_VTURB
        break;

    case IO_DPP:
#ifdef JD_DPP
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].Dpp = *fp++;
        }
#endif // JD_DPP
        break;

    case IO_BFLD: /* Magnetic field */
#ifdef MAGNETIC
        for (int n = 0; n < pc; n++)
        {
            for (int k = 0; k < 3; k++)
            {
                SphP[offset_gas + n].BPred[k] = *fp++;
            }
            SphP[offset_gas + n].divB = 0;
#ifdef MAGNETICZERO
            for (int k = 0; k < 3; k++)
            {
                SphP[offset_gas + n].BPred[k] = 0.0;
            }
#endif // MAGNETICZERO
#ifdef DIVBCLEANING_TRICCO
            SphP[offset_gas + n].Psi = 0;
            SphP[offset_gas + n].PsiPred = 0;
#endif // DIVBCLEANING_TRICCO
#ifdef DIVBCLEANING_DEDNER
            SphP[offset_gas + n].Phi = 0;
            SphP[offset_gas + n].PhiPred = 0;
#endif // DIVBCLEANING_DEDNER
        }
#endif // MAGNETIC
        break;

    case IO_LMBCR_pNORM:
#if (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_PROTONS))
        for (int n = 0; n < pc; n++)
            for (int k = 0; k < LMB_CR_PROTONS; k++)
            {
                SphP[offset_gas + n].CRpNorm[k] = *fp++;
                SphP[offset_gas + n].CRpNorm[k] = pow(10.0, SphP[offset_gas + n].CRpNorm[k]);
            }
#endif // (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_PROTONS))
        break;

    case IO_LMBCR_eNORM:
#if (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_ELECTRONS))
        for (int n = 0; n < pc; n++)
        {
            for (int k = 0; k < LMB_CR_ELECTRONS; k++)
            {
                SphP[offset_gas + n].CReNorm[k] = *fp++;
                SphP[offset_gas + n].CReNorm[k] = pow(10.0, SphP[offset_gas + n].CReNorm[k]);
            }
        }
#endif // (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_ELECTRONS))
        break;

    case IO_LMBCR_pSLOPE:
#if (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_PROTONS))
        for (int n = 0; n < pc; n++)
        {
            for (int k = 0; k < LMB_CR_PROTONS; k++)
            {
                SphP[offset_gas + n].CRpSlope[k] = *fp++;
            }
        }
#endif // (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_PROTONS))
        break;

    case IO_LMBCR_eSLOPE:
#if (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_ELECTRONS))
        for (int n = 0; n < pc; n++)
        {
            for (int k = 0; k < LMB_CR_ELECTRONS; k++)
            {
                SphP[offset_gas + n].CReSlope[k] = *fp++;
            }
        }
#endif // (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_ELECTRONS))
        break;

    case IO_LMBCR_pCUT:
#if (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_PROTONS))
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].CRpCut = *fp++;
        }
#endif // (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_PROTONS))
        break;

    case IO_LMBCR_eCUT:
#if (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_ELECTRONS))
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].CReCut = *fp++;
        }
#endif // (defined(LMB_SPECTRAL_CRs_FROM_ICS) && defined(LMB_CR_ELECTRONS))
        break;

    case IO_LMBCR_pPRESSURE:
#ifdef LMB_SPECTRAL_CRs_PRESSURE_FROM_ICS
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].CRpPressure = *fp++;
        }
#endif // LMB_SPECTRAL_CRs_PRESSURE_FROM_ICS
        break;

    case IO_LMBCR_ePRESSURE:
#ifdef LMB_SPECTRALCRs_PRESSURE_FROM_ICS
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].CRePressure = *fp++;
        }
#endif // LMB_SPECTRALCRs_PRESSURE_FROM_ICS
        break;

    case IO_RHO_OLD:
#ifdef READ_RHO_OLD
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].DensityOld = *fp++;
        }
#endif // READ_RHO_OLD
        break;

    case IO_MACH:
#ifdef READ_MACH
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].Shock_Mach = *fp++;
        }
#endif // READ_MACH
        break;

    case IO_BHMASS:
#ifdef BLACK_HOLES
        for (int n = 0; n < pc; n++)
        {
            BPP(offset + n).BH_Mass = *fp++;
        }
#endif // BLACK_HOLES
        break;

    case IO_BHMDOT:
#ifdef BLACK_HOLES
        for (int n = 0; n < pc; n++)
        {
            BPP(offset + n).BH_Mdot = *fp++;
        }
#endif // BLACK_HOLES
        break;

    case IO_BH_Kin_ConeAxis:
#if (defined(BLACK_HOLES) && defined(PB_BH_KIN_EJECT_PART_INSIDE_CONE))
        for (int n = 0; n < pc; n++)
        {
            for (int k = 0; k < 3; k++)
            {
                P[offset + n].UnitVector_AGN_Wind[k] = (float)*fp++;
            }
        }
#endif // BLACK_HOLES && PB_BH_KIN_EJECT_PART_INSIDE_CONE
        break;

    case IO_BHPROGS:
#ifdef BLACK_HOLES
        for (int n = 0; n < pc; n++)
        {
            BPP(offset + n).BH_CountProgs = *fp++;
        }
#endif // BLACK_HOLES
        break;

    case IO_BHMRAD:
        break;

    case IO_BHSPIN:
#if defined(BLACK_HOLES) && defined(LS_BLACK_HOLES_SPIN_EVOLUTION)
        for (int n = 0; n < pc; n++)
        {
            for (int k = 0; k < 3; k++)
            {
                BPP(offset + n).BH_Spin[k] = (float)*fp++;
            }
        }
#endif // defined(BLACK_HOLES) && defined(LS_BLACK_HOLES_SPIN_EVOLUTION)
        break;

    case IO_DUSTL:

#if defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                for (int k = 0; k < LT_NMetP; k++)
                {
                    SphP[offset_gas + n].DustL[k] = (float)*fp++;
                }
            }
        }
#endif // defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        break;

    case IO_DUSTS:
#if defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                for (int k = 0; k < LT_NMetP; k++)
                {
                    SphP[offset_gas + n].DustS[k] = (float)*fp++;
                }
            }
        }
#endif // defined(LT_STELLAREVOLUTION) && defined(GL_CR_DUST)
        break;

    case IO_Zs:
#ifdef LT_STELLAREVOLUTION
        if (type == 4)
        {
            for (int n = 0; n < pc; n++)
            {
                for (int k = 0; k < LT_NMetP; k++)
                {
                    MPP(offset + n).Metals[k] = (float)*fp++;
                }
            }
        }
        else if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                for (int k = 0; k < LT_NMetP; k++)
                {
                    SphP[offset_gas + n].Metals[k] = (float)*fp++;
                }
            }
        }
#endif // LT_STELLAREVOLUTION
        break;

    case IO_ZAGE:
#ifdef LT_ZAGE
        if (type == 4)
        {
            for (int n = 0; n < pc; n++)
            {
                MPP(offset + n).ZAge = *fp++;
            }
        }
        else if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                /* note this is not the weight that was used when the snapshot has been written */
                SphP[offset_gas + n].ZAgeW = get_metalmass(SphP[offset_gas + n].Metals);
#ifndef LT_LOGZAGE
                SphP[offset_gas + n].ZAge = *fp++ * SphP[offset_gas + n].ZAgeW;
#else // LT_LOGZAGE
                if (SphP[offset_gas + n].ZAgeW > 0)
                {
                    SphP[offset_gas + n].ZAge = log10(*fp++ * SphP[offset_gas + n].ZAgeW);
                }
                else
                {
                    SphP[offset_gas + n].ZAge = 0;
                }
#endif // LT_LOGZAGE
            }
        }
#endif // LT_ZAGE
        break;

    case IO_ZAGE_LLV:
#ifdef LT_ZAGE_LLV
        if (type == 4)
        {
            for (int n = 0; n < pc; n++)
            {
                MPP(offset + n).ZAge_llv = *fp++;
            }
        }
        else if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                /* note this is not the weight that was used when the snapshot has been written */
                SphP[offset_gas + n].ZAgeW_llv = SphP[offset_gas + n].Metals[Iron];
#ifndef LT_LOGZAGE
                SphP[offset_gas + n].ZAge_llv = *fp++ * SphP[offset_gas + n].ZAgeW_llv;
#else // LT_LOGZAGE
                if (SphP[offset_gas + n].ZAgeW_llv > 0)
                {
                    SphP[offset_gas + n].ZAge_llv = log10(*fp++ * SphP[offset_gas + n].ZAgeW_llv);
                }
                else
                {
                    SphP[offset_gas + n].ZAge_llv = 0;
                }
#endif // LT_LOGZAGE
            }
        }
#endif // LT_ZAGE_LLV
        break;

    case IO_iMass:
#ifdef LT_STELLAREVOLUTION
        if (type == 4)
        {
            for (int n = 0; n < pc; n++)
            {
                MPP(offset + n).iMass = *fp++;
            }
        }
#endif // LT_STELLAREVOLUTION
        break;

    case IO_CONTRIB:
#if defined(LT_STELLAREVOLUTION) && defined(LT_TRACK_CONTRIBUTES)
        if (type == 4)
        {
            for (int n = 0; n < pc; n++)
            {
                MPP(offset + n).contrib = *contribp++;
            }
        }
        else if (type == 0)
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].contrib = *contribp++;
            }
#endif // defined(LT_STELLAREVOLUTION) && defined(LT_TRACK_CONTRIBUTES)
        break;

    case IO_DMHSML:
#if defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        for (int n = 0; n < pc; n++)
        {
            P[offset + n].DM_Hsml = *fp_single++;
        }
#endif // defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        break;

    case IO_DMDENSITY:
#if defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        for (int n = 0; n < pc; n++)
        {
            P[offset + n].u.DM_Density = *fp_single++;
        }
#endif // defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        break;

    case IO_DMVELDISP:
#if defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        for (int n = 0; n < pc; n++)
        {
            P[offset + n].v.DM_VelDisp = *fp_single++;
        }
#endif //  defined(SUBFIND_RESHUFFLE_CATALOGUE) && defined(SUBFIND)
        break;

    case IO_FB_M_H: /* particle hot mass */
#ifdef GM_MUPPI
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].M_h = *fp_single++;
            }
        }
#endif // GM_MUPPI
        break;

    case IO_FB_M_C: /* particle cold mass */
#ifdef GM_MUPPI
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].M_c = *fp_single++;
            }
        }
#endif // GM_MUPPI
        break;

    case IO_FB_M_MO: /* particle molecular mass */
#if defined(GM_MUPPI) && defined(MV_OUTPUT_MMOL)
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset + n].Fcoll = *fp_single++;
            }
        }
#endif //  defined (GM_MUPPI) && defined(MV_OUTPUT_MMOL)
        break;

    case IO_FB_E_H: /* particle hot energy */
#ifdef GM_MUPPI
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].E_h = *fp_single++;
                SphP[offset_gas + n].E_h *= 1.e50 / All.UnitEnergy_in_cgs;
            }
        }
#endif // GM_MUPPI
        break;

    case IO_FB_M_SF: /* particle SF mass */
#ifdef GM_MUPPI
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].M_sf = *fp_single++;
            }
        }
#endif
        break;

    case IO_FB_MF: /* number of time steps in multiphase */
#ifdef GM_MUPPI
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].MultiPhase = *ip_single++;
            }
        }
#endif // GM_MUPPI
        break;

    case IO_FB_NMF: /* number of multiphase stages */
#ifdef GM_MUPPI
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].NMF = *ip_single++;
            }
        }
#endif // GM_MUPPI
        break;

    case IO_FB_EOUT: /* Energy output from MP particles */
#ifdef GM_MUPPI
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].E_out = *fp_single++;
                SphP[offset_gas + n].E_out *= 1.e50 / All.UnitEnergy_in_cgs;
            }
        }
#endif // GM_MUPPI
        break;

    case IO_FB_EREC: /* Energy received from  MP particles */
#ifdef GM_MUPPI
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].E_rec = *fp_single++;
                SphP[offset_gas + n].E_rec *= 1.e50 / All.UnitEnergy_in_cgs;
            }
        }
#endif // GM_MUPPI
        break;

    case IO_FB_CLOCK: /* time to still pass in MP */
#ifdef GM_MUPPI
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].clock = *fp_single++;
            }
        }
#endif // GM_MUPPI
        break;

    case IO_FB_E_TOT_0: /* multi phase hot energy time i-1 */
#ifdef GM_MUPPI
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].Egy_tot_0 = *fp_single++;
                SphP[offset_gas + n].Egy_tot_0 *= 1.e50 / All.UnitEnergy_in_cgs;
            }
        }
#endif // GM_MUPPI

    case IO_FB_TDYN: /* cold phase dynamical time */
#ifdef GM_MUPPI
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].tdyn = *fp_single++;
            }
        }
        break;

    case IO_FB_TSTARTMP:
        if (type == 0)
        {
            for (int n = 0; n < pc; n++)
            {
                SphP[offset_gas + n].t_startMP = *fp_single++;
            }
        }
        break;
#endif // GM_MUPPI

    case IO_CLDX:
#ifdef LT_STELLAREVOLUTION
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].XColdCloud = *fp++;
        }
#endif // GM_MUPPI
        break;

    case IO_HTEMP:
#ifdef LT_STELLAREVOLUTION
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].Temperature = *fp++;
        }
#endif // LT_STELLAREVOLUTION
        break;

    case IO_TEMP:
#ifdef LT_METAL_COOLING_WAL
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].Temperature = *fp++;
        }
#endif // LT_METAL_COOLING_WAL
        break;

#ifdef GT_DUST
    case IO_DVEL: /* relative velocities */
        for (int n = 0; n < pc; n++)
        {
            for (int k = 0; k < 3; k++)
            {
                SphP[offset_gas + n].DeltaVel[k] = *fp++;
            }
        }
        break;

    case IO_DFRC: /* dust fraction */
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].s = *fp++;
        }
        break;

    case IO_DRAG:
        for (int n = 0; n < pc; n++)
        {
            SphP[offset_gas + n].DragCoefficient = *fp++;
        }
        break;
#endif // GT_DUST

        /* the other input fields (if present) are not needed to define the
           initial conditions of the code */

    case IO_SFR:
    case IO_ZSMOOTH:
    case IO_allZSMOOTH:
    case IO_POT:
    case IO_ACCEL:
    case IO_DTENTR:
    case IO_STRESSDIAG:
    case IO_STRESSOFFDIAG:
    case IO_STRESSBULK:
    case IO_SHEARCOEFF:
    case IO_PRESSURE_ANISO:
    case IO_TSTP:
    case IO_DBDT:
    case IO_DIVB:
    case IO_ABVC:
    case IO_COOLRATE:
    case IO_CONDRATE:
    case IO_COOLTIME:
    case IO_DENN:
    case IO_AMDC:
    case IO_PHI:
    case IO_XPHI:
    case IO_GRADPHI:
    case IO_ROTB:
    case IO_SROTB:
    case IO_HSMS:
    case IO_ACRS:
    case IO_ACRB:
    case IO_AGS_SOFT:
    case IO_AGS_DENS:
    case IO_AGS_ZETA:
    case IO_AGS_OMEGA:
    case IO_AGS_CORR:
    case IO_AGS_NGBS:
        break;

    case IO_LASTENTRY:
        ENDRUN("Last entry reached");
        break;
    default:
        VERBOSE(1, "Warning in empty read buffer: case unknown");
    }
}

/**
 * @brief Validates the consistency of the box size between the parameter file and the initial conditions (IC) file.
 *
 * This function checks if the box size specified in the parameter file (`All.BoxSize`) matches
 * the box size from the IC file (`All.Boxsize_from_IC`). If there is a mismatch, the program
 * terminates with an error message indicating the discrepancy.
 *
 * @note The function assumes that `All.BoxSize` is non-zero. If `All.BoxSize` is zero, the check is skipped.
 *
 * @throws Terminates the program with an error message if the box sizes do not match.
 */
void check_boxsize(double Boxsize_from_IC)
{
    if ((All.BoxSize != 0) && (All.BoxSize != Boxsize_from_IC))
    {
#if (EXPERT_LEVEL < 42)
        ENDRUN_ANY(
            "Boxsize of IC file does not agree with the one in the parameter file.\nIC boxsize = %g, parameter file "
            "boxsize = %g\nPlease check your parameter file and/or IC file.",
            All.BoxSize, Boxsize_from_IC);
#else // EXPERT_LEVEL
        VERBOSE(0,
                "\nWarning!\nBoxsize of IC file does not agree with the one in the parameter file.\nIC boxsize = %g, "
                "parameter file "
                "boxsize = %g\n",
                All.BoxSize, Boxsize_from_IC);
#endif // EXPERT_LEVEL
    }
}

/**
 * @brief Reads a snapshot file.
 *
 * This function reads a snapshot file and distributes the data it contains
 * to tasks 'readTask' to 'lastTask'.
 *
 * @param fname Name of the snapshot file.
 * @param readTask Task that reads the snapshot file.
 * @param lastTask Last task that reads the snapshot file.
 */
void read_file(char *fname, int readTask, int lastTask)
{
    size_t blockmaxlen;
    unsigned int blksize1, blksize2;
    MPI_Status status;
    FILE *fd = 0;
    char label[4], buf[500];
    unsigned int npart;
    int nextblock;
    unsigned int typelist[6];
    enum iofields blocknr;
    size_t bytes;

#ifdef HAVE_HDF5
    int rank, pcsum;
    hid_t hdf5_file = 0, hdf5_grp[6], hdf5_dataspace_in_file;
    hid_t hdf5_datatype = 0, hdf5_dataspace_in_memory, hdf5_dataset;
    hsize_t dims[2], count[2], start[2];
#endif // HAVE_HDF5

#ifdef GM_MUPPI
    FILE *FdMuppi = 0x0, *fd_muppi_back;
    char fmuppiname[500];
#endif // GM_MUPPI

#define SKIP                                                                                                           \
    {                                                                                                                  \
        my_fread(&blksize1, sizeof(int), 1, fd);                                                                       \
    }
#define SKIP2                                                                                                          \
    {                                                                                                                  \
        my_fread(&blksize2, sizeof(int), 1, fd);                                                                       \
    }

    if (ThisTask == readTask)
    {
        if (All.ICFormat == 1 || All.ICFormat == 2)
        {
            if (!(fd = fopen(fname, "r")))
            {
                ENDRUN_ANY("Can't open file `%s' for reading initial conditions. ", fname);
            }

#ifdef GM_MUPPI
            sprintf(fmuppiname, "%s.muppi", fname);
            if ((FdMuppi = fopen(fmuppiname, "r")) != 0x0)
            {
                fd_muppi_back = fd;
            }
            else
            {
                VERBOSE_ALL(0, "can't open auxiliary file %s ", fmuppiname);
            }
#endif // GM_MUPPI

            if (All.ICFormat == 2)
            {
                SKIP;
                swap_file = blksize1;
                my_fread(&label, sizeof(char), 4, fd);
                my_fread(&nextblock, sizeof(int), 1, fd);
                swap_Nbyte((char *)&nextblock, 1, 4);
                VERBOSE_ALL(2, "Reading header => '%c%c%c%c' (%d byte) ", label[0], label[1], label[2], label[3],
                            nextblock);
                SKIP2;
            }

            SKIP;
            if (All.ICFormat == 1)
            {
                if (blksize1 != 256)
                {
                    swap_file = 1;
                }
            }
            my_fread(&header, sizeof(header), 1, fd);
            SKIP2;
            swap_Nbyte((char *)&blksize1, 1, 4);
            swap_Nbyte((char *)&blksize2, 1, 4);

            if (blksize1 != 256 || blksize2 != 256)
            {
                ENDRUN_ANY("Incorrect header format.");
                /* Probable error is wrong size of fill[] in header file. Needs to be 256 bytes in total. */
            }
            swap_header();

#ifdef PATCH_IO
            VERBOSE(2, "Task %d: WARNING, PATCHING HEADER FOR MagneticumDM simulation !!! ", ThisTask);
            header.mass[2] = header.mass[1];
            header.mass[1] = header.mass[0];
            header.mass[0] = 0;
            header.npart[2] = header.npart[1];
            header.npart[1] = header.npart[0];
            header.npart[0] = 0;
            header.npartTotal[2] = header.npartTotal[1];
            header.npartTotal[1] = header.npartTotal[0];
            header.npartTotal[0] = 0;
            header.npartTotalHighWord[2] = header.npartTotalHighWord[1];
            header.npartTotalHighWord[1] = header.npartTotalHighWord[0];
            header.npartTotalHighWord[0] = 0;
#endif // PATCH_IO
        }

#ifdef HAVE_HDF5
        if (All.ICFormat == 3)
        {
            read_header_attributes_in_hdf5(fname);

            hdf5_file = H5Fopen(fname, H5F_ACC_RDONLY, H5P_DEFAULT);

            for (int type = 0; type < 6; type++)
            {
                if (header.npart[type] > 0)
                {
                    sprintf(buf, "/PartType%d", type);
                    hdf5_grp[type] = H5Gopen2(hdf5_file, buf, H5P_DEFAULT);
                }
            }
        }
#endif // HAVE_HDF5
       // Check if boxsize of ICs agree with parameterfile
        if (All.ComovingIntegrationOn)
        {
            if (All.PeriodicBoundariesOn == 1)
            {
                check_boxsize(header.BoxSize);
            }
        }

        for (int task = readTask + 1; task <= lastTask; task++)
        {
            MPI_Ssend(&header, sizeof(header), MPI_BYTE, task, TAG_HEADER, MYMPI_COMM_WORLD);
            MPI_Ssend(&swap_file, 1, MPI_INT, task, TAG_SWAP, MYMPI_COMM_WORLD);

#ifdef GM_MUPPI
            MPI_Ssend(&FdMuppi, sizeof(FILE *), MPI_BYTE, task, TAG_MPPI, MYMPI_COMM_WORLD);
#endif // GM_MUPPI
        }
    }
    else
    {
        MPI_Recv(&header, sizeof(header), MPI_BYTE, readTask, TAG_HEADER, MYMPI_COMM_WORLD, &status);
        MPI_Recv(&swap_file, 1, MPI_INT, readTask, TAG_SWAP, MYMPI_COMM_WORLD, &status);

#ifdef GM_MUPPI
        MPI_Recv(&FdMuppi, sizeof(FILE *), MPI_BYTE, readTask, TAG_MPPI, MYMPI_COMM_WORLD, &status);
#endif // GM_MUPPI
    }

#ifdef INPUT_IN_DOUBLEPRECISION
    ENDRUN_IF(header.flag_doubleprecision == 0,
              "Problem: Code compiled with INPUT_IN_DOUBLEPRECISION, but input files are in single precision!");
#else // INPUT_IN_DOUBLEPRECISION
    ENDRUN_IF(header.flag_doubleprecision,
              "Problem: Code not compiled with INPUT_IN_DOUBLEPRECISION, but input files are in double precision!");
#endif // INPUT_IN_DOUBLEPRECISION

    if (All.TotNumPart == 0)
    {
        if (header.num_files <= 1)
        {
            for (int i = 0; i < 6; i++)
            {
                header.npartTotal[i] = header.npart[i];
#ifdef SFR
                header.npartTotalHighWord[i] = 0;
#endif // SFR
            }
        }

        All.TotN_gas = header.npartTotal[0] + (((long long)header.npartTotalHighWord[0]) << 32);
#ifdef SFR
        All.TotN_stars = header.npartTotal[4] + (((long long)header.npartTotalHighWord[4]) << 32);
#endif // SFR
        All.TotNumPart = 0;
        for (int i = 0; i < 6; i++)
        {
            All.TotNumPart += header.npartTotal[i];
            All.TotNumPart += (((long long)header.npartTotalHighWord[i]) << 32);
        }

#ifdef GENERATE_GAS_IN_ICS
        if (RestartFlag == 0)
        {
            VERBOSE(2, "  Generating space for GAS particles ... ");

            All.TotN_gas += header.npartTotal[1];
            All.TotN_gas += (((long long)header.npartTotalHighWord[1]) << 32);
            All.TotNumPart += header.npartTotal[1];
            All.TotNumPart += (((long long)header.npartTotalHighWord[1]) << 32);
        }
#endif // GENERATE_GAS_IN_ICS

        for (int i = 0; i < 6; i++)
        {
            All.MassTable[i] = header.mass[i];
        }

        All.MaxPart =
            (int)(All.PartAllocFactor * (All.TotNumPart / NTask)); /* sets the maximum number of particles that may */
        All.MaxPartSph = (int)(All.PartAllocFactor * (All.TotN_gas / NTask)); /* sets the maximum number of particles
                                         that may reside on a processor */
        VERBOSE(2, "Task %d/%d/%d: MaxPart %d, MaxSphP %d (%lld,%lld) ", ThisTask, readTask, lastTask, All.MaxPart,
                All.MaxPartSph, All.TotNumPart, All.TotN_gas);

#ifdef CS_MODEL
        All.MaxPartStars = (int)(All.MaxPartSph * GENERATIONS);
        VERBOSE(2, "Task %d/%d/%d: MaxPartStars %d\n", ThisTask, readTask, lastTask, All.MaxPartStars);
#endif // CS_MODEL

#ifdef INHOMOG_GASDISTR_HINT
        All.MaxPartSph = All.MaxPart;
#endif // INHOMOG_GASDISTR_HINT

#ifdef LT_STELLAREVOLUTION
        if (All.TotN_stars == 0)
        {
            All.MaxPartMet = All.PartAllocFactor * (All.TotN_gas / NTask) * All.SFfactor * All.Generations;
        }
        else
        {
            All.MaxPartMet = All.PartAllocFactor *
                             (All.TotN_stars / NTask + (All.TotN_gas / NTask) * All.SFfactor * All.Generations);
        }

        VERBOSE(2, "       MaxStarPart %d (%lld,%lld,%g,%d) ", All.MaxPartMet, All.TotN_gas, All.TotN_stars,
                All.SFfactor, All.Generations);

#endif // LT_STELLAREVOLUTION

#ifdef BLACK_HOLES
        if (All.TotBHs == 0)
        {
            All.MaxPartBH = All.PartAllocFactor * (All.TotN_gas / NTask) * All.BlackHoleFormationFactor;
        }
        else
        {
            All.MaxPartBH =
                All.PartAllocFactor * (All.TotBHs / NTask + (All.TotN_gas / NTask) * All.BlackHoleFormationFactor);
        }
        VERBOSE(2, "       MaxBlackHolePart %d (%lld,%d,%g) ", All.MaxPartBH, All.TotN_gas, All.TotBHs,
                All.BlackHoleFormationFactor);
#endif // BLACK_HOLES

        allocate_memory();

        if (!(CommBuffer = mymalloc("CommBuffer", bytes = All.BufferSize * 1024 * 1024)))
        {
            ENDRUN("Failed to allocate memory for `CommBuffer' (%g MB). ", bytes / (1024.0 * 1024.0));
        }

        if (RestartFlag >= 2)
        {
            All.Time = All.TimeBegin = header.time;
            set_cosmo_factors_for_current_time();
        }

#ifdef LT_STELLAREVOLUTION
        time_age = get_age(All.Time);
#endif // LT_STELLAREVOLUTION
    }

    if (ThisTask == readTask)
    {
        unsigned int n_in_file = 0;
        for (int i = 0; i < 6; i++)
        {
            n_in_file += header.npart[i];
        }

        VERBOSE(
            2, "Total Number of Particles: %llu ",
            header.npartTotal[0] + header.npartTotal[1] + header.npartTotal[2] + header.npartTotal[3] +
                header.npartTotal[4] + header.npartTotal[5] + (((long long)header.npartTotalHighWord[0]) << 32) +
                (((long long)header.npartTotalHighWord[1]) << 32) + (((long long)header.npartTotalHighWord[2]) << 32) +
                (((long long)header.npartTotalHighWord[3]) << 32) + (((long long)header.npartTotalHighWord[4]) << 32) +
                (((long long)header.npartTotalHighWord[5]) << 32));
        VERBOSE(2,
                "\nreading file `%s' on task=%d (contains %u particles.)\n"
                "distributing this file to tasks %d-%d\n"
                "Type 0 (gas):   %8u  (tot=%6d%09d) masstab=%g\n"
                "Type 1 (halo):  %8u  (tot=%6d%09d) masstab=%g\n"
                "Type 2 (disk):  %8u  (tot=%6d%09d) masstab=%g\n"
                "Type 3 (bulge): %8u  (tot=%6d%09d) masstab=%g\n"
                "Type 4 (stars): %8u  (tot=%6d%09d) masstab=%g\n"
                "Type 5 (bndry): %8u  (tot=%6d%09d) masstab=%g \n",
                fname, ThisTask, n_in_file, readTask, lastTask, header.npart[0],
                (int)(header.npartTotal[0] / 1000000000), (int)(header.npartTotal[0] % 1000000000), All.MassTable[0],
                header.npart[1], (int)(header.npartTotal[1] / 1000000000), (int)(header.npartTotal[1] % 1000000000),
                All.MassTable[1], header.npart[2], (int)(header.npartTotal[2] / 1000000000),
                (int)(header.npartTotal[2] % 1000000000), All.MassTable[2], header.npart[3],
                (int)(header.npartTotal[3] / 1000000000), (int)(header.npartTotal[3] % 1000000000), All.MassTable[3],
                header.npart[4], (int)(header.npartTotal[4] / 1000000000), (int)(header.npartTotal[4] % 1000000000),
                All.MassTable[4], header.npart[5], (int)(header.npartTotal[5] / 1000000000),
                (int)(header.npartTotal[5] % 1000000000), All.MassTable[5]);
    }

    int ntask = lastTask - readTask + 1;

    /* to collect the gas particles all at the beginning (in case several
       snapshot files are read on the current CPU) we move the collisionless
       particles such that a gap of the right size is created */
    unsigned int nall = 0;
    for (int type = 0; type < 6; type++)
    {
        unsigned int n_in_file = header.npart[type];

        unsigned int n_for_this_task = n_in_file / ntask;
        if ((ThisTask - readTask) < (long int)(n_in_file % ntask))
        {
            n_for_this_task++;
        }

        if (type == 0)
        {
            if ((long int)(N_gas + n_for_this_task) > All.MaxPartSph)
            {
                ENDRUN("Not enough space on task=%d for SPH particles (space for %d, need at least %d) ", ThisTask,
                       All.MaxPartSph, N_gas + n_for_this_task);
            }
        }

        nall += n_for_this_task;
    }

    ENDRUN_IF(NumPart + nall > (unsigned int)All.MaxPart,
              "Not enough space on task=%d (space for %d, need at least %d) ", ThisTask, All.MaxPart, NumPart + nall);

    // This invalidates the pointers where particles are linked to their extra physics data field
    // Therefore this breaks down when reading multiple files to one MPI rank.
    // This is now done by bookkeeping offsets for all components and sorting gas particles back
    // to the front at the end of teh reading
    //  memmove(&P[N_gas + nall], &P[N_gas], (NumPart - N_gas) * sizeof(struct particle_data));

// set file to 0x0 for the creation of IO matrix
#ifndef GM_MUPPI
    FILE *FdMuppi = 0x0;
#endif // GM_MUPPI

    // create IO matrix
    IO_Matrix_class IOMatrixClass(FdMuppi);

    for (int bnr = 0; bnr < IO_LASTENTRY; bnr++)
    {
        blocknr = (enum iofields)bnr;

        if (blocknr == IO_LASTENTRY)
        {
            break;
        }

#if defined(GM_DMVELS) && defined(GM_DMVELS_OUTPUT) /* no need to read these in input */
        if (blocknr == IO_DM_AVE_VEL || blocknr == IO_DM_AVE_SIG || blocknr == IO_DM_NPART)
        {
            continue;
        }
#endif // defined(GM_DMVELS) && defined(GM_DMVELS_OUTPUT)

        // get index to define matrix index to read
        int matrix_ind = IOMatrixClass.get_matrix_ind(RestartFlag);

        // check read condition depending on RestartFlag
        if (IOMatrixClass.IOmatrix[blocknr][matrix_ind])
        {
            if (ThisTask == readTask && (ThisTask == 0 || VERBOSE_LEVEL > 2))
            {
                get_dataset_name(blocknr, buf);
                VERBOSE_ALL(2, "Task %d: reading block %d (%s)  ", ThisTask, bnr, buf);
            }

            int bytes_per_blockelement = get_bytes_per_blockelement(blocknr, 1);

            blockmaxlen = (size_t)((All.BufferSize * 1024 * 1024) / bytes_per_blockelement);

            npart = get_particles_in_block(blocknr, &typelist[0]);

            if (ThisTask == readTask && (ThisTask == 0 || VERBOSE_LEVEL > 2))
            {
                VERBOSE_ALL(2, "Task %d: reading %u [%u,%u,%u,%u,%u,%d]  ", ThisTask, npart, typelist[0], typelist[1],
                            typelist[2], typelist[3], typelist[4], typelist[5]);
            }

            if (npart > 0)
            {
                if (blocknr != IO_DMHSML && blocknr != IO_DMDENSITY && blocknr != IO_DMVELDISP)
                {
                    if (ThisTask == readTask)
                    {
#ifdef LT_TRACK_CONTRIBUTES
                        if (blocknr == IO_CONTRIB)
                        {
                            fd = FdTrck;
                        }
#endif // LT_TRACK_CONTRIBUTES
#ifdef GM_MUPPI
                        if (blocknr == IO_FB_EOUT || blocknr == IO_FB_EREC || blocknr == IO_FB_CLOCK ||
                            blocknr == IO_FB_E_TOT_0 || blocknr == IO_FB_TDYN || blocknr == IO_FB_TCOOL ||
                            blocknr == IO_FB_TSTARTMP || blocknr == IO_FB_EKINREC)
                        {
                            fd = FdMuppi;
                        }
#endif // GM_MUPPI

                        if (All.ICFormat == 2)
                        {

                            if (ThisTask == readTask && blocknr == IO_POS && (ThisTask == 0 || VERBOSE_LEVEL > 2))
                            {
                                VERBOSE_ALL(2, "Task %d:   Reading POS,  npart=%d ", ThisTask, npart);
                            }
                            get_Tab_IO_Label(blocknr, label);
                            find_block(label, fd);
                        }

                        if (All.ICFormat == 1 || All.ICFormat == 2)
                        {
                            SKIP;
                        }
                    }
                }

                // Here we re-set the different offsets to the previously read number of particles for each block
                size_t nread = 0;
                for (unsigned int type = 0, offset = NumPart, offset_gas = N_gas, offset_stars = N_stars,
                                  offset_bhs = N_BHs;
                     type < 6; type++)
                {
                    unsigned int n_in_file = header.npart[type];
#ifdef HAVE_HDF5
                    pcsum = 0;
#endif // HAVE_HDF5
                    if (typelist[type] == 0)
                    {
                        unsigned int n_for_this_task = n_in_file / ntask;
                        if ((ThisTask - readTask) < (long int)(n_in_file % ntask))
                        {
                            n_for_this_task++;
                        }

                        offset += n_for_this_task;
                    }
                    else
                    {
                        for (int task = readTask; task <= lastTask; task++)
                        {
                            unsigned int n_for_this_task = n_in_file / ntask;
                            if ((task - readTask) < (long int)(n_in_file % ntask))
                            {
                                n_for_this_task++;
                            }

                            if (task == ThisTask)
                            {
                                ENDRUN_IF(NumPart + n_for_this_task > (unsigned int)All.MaxPart,
                                          "too many particles. %d %d %d ", NumPart, n_for_this_task, All.MaxPart);
                            }

                            if (ThisTask == readTask && blocknr == IO_POS && (ThisTask == 0 || VERBOSE_LEVEL > 2))
                            {
                                VERBOSE_ALL(2, "Task %d:    type = %d, offset = %d, n_for_this_task = %d ", ThisTask,
                                            type, offset, n_for_this_task);
                                if (type == 0)
                                {
                                    VERBOSE_ALL(2, "Task %d:    offset_gas = %d, N_gas = %d ", ThisTask, offset_gas,
                                                N_gas);
                                }
                                if (type == 1 || type == 2 || type == 3)
                                {
                                    VERBOSE_ALL(2, "Task %d:    offset_dm = %d, NumPart = %d ", ThisTask, offset,
                                                NumPart);
                                }
#ifdef LT_STELLAREVOLUTION
                                if (type == 4)
                                {
                                    VERBOSE_ALL(2, "Task %d:    offset_stars = %d, N_stars = %d ", ThisTask,
                                                offset_stars, N_stars);
                                }
#endif // LT_STELLAREVOLUTION
#ifdef BLACK_HOLES
                                if (type == 5)
                                {
                                    printf("Task %d:    offset_bhs = %d, N_BHs = %d ", ThisTask, offset_bhs, N_BHs);
                                }
#endif // BLACK_HOLES
                            }
                            // Note that we shop here the reading due to teh buffer size, so offsets have to be
                            // increased after each segment which was read
                            do
                            {
                                unsigned int pc = n_for_this_task;

                                if (pc > (unsigned int)blockmaxlen)
                                {
                                    pc = blockmaxlen;
                                }

                                if (ThisTask == readTask)
                                {
                                    if (All.ICFormat == 1 || All.ICFormat == 2)
                                    {
                                        if (blocknr != IO_DMHSML && blocknr != IO_DMDENSITY && blocknr != IO_DMVELDISP)
                                        {
                                            my_fread(CommBuffer, bytes_per_blockelement, pc, fd);
                                            nread += pc;
                                        }
                                        else
                                        {
                                            nread += pc;
                                        }
                                    }

#ifdef HAVE_HDF5
                                    if (All.ICFormat == 3 && pc > 0)
                                    {
                                        get_dataset_name(blocknr, buf);
                                        hdf5_dataset = H5Dopen2(hdf5_grp[type], buf, H5P_DEFAULT);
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

                                        hdf5_dataspace_in_file = H5Screate_simple(rank, dims, NULL);

                                        dims[0] = pc;
                                        hdf5_dataspace_in_memory = H5Screate_simple(rank, dims, NULL);

                                        start[0] = pcsum;
                                        start[1] = 0;

                                        count[0] = pc;
                                        count[1] = get_values_per_blockelement(blocknr);
                                        pcsum += pc;

                                        H5Sselect_hyperslab(hdf5_dataspace_in_file, H5S_SELECT_SET, start, NULL, count,
                                                            NULL);

                                        switch (get_datatype_in_block(blocknr))
                                        {
                                        case 0:
                                            hdf5_datatype = H5Tcopy(H5T_NATIVE_UINT);
                                            break;
                                        case 1:
#ifdef INPUT_IN_DOUBLEPRECISION
                                            hdf5_datatype = H5Tcopy(H5T_NATIVE_DOUBLE);
#else // INPUT_IN_DOUBLEPRECISION
                                            hdf5_datatype = H5Tcopy(H5T_NATIVE_FLOAT);
#endif // INPUT_IN_DOUBLEPRECISION
                                            break;
                                        case 2:
                                            hdf5_datatype = H5Tcopy(H5T_NATIVE_UINT64);
                                            break;
                                        }

                                        H5Dread(hdf5_dataset, hdf5_datatype, hdf5_dataspace_in_memory,
                                                hdf5_dataspace_in_file, H5P_DEFAULT, CommBuffer);

                                        H5Tclose(hdf5_datatype);
                                        H5Sclose(hdf5_dataspace_in_memory);
                                        H5Sclose(hdf5_dataspace_in_file);
                                        H5Dclose(hdf5_dataset);
                                    }
#endif // HAVE_HDF5
                                }

                                if (ThisTask == readTask && task != readTask && pc > 0)
                                {
                                    MPI_Ssend(CommBuffer, bytes_per_blockelement * pc, MPI_BYTE, task, TAG_PDATA,
                                              MYMPI_COMM_WORLD);
                                }

                                if (ThisTask != readTask && task == ThisTask && pc > 0)
                                {
                                    MPI_Recv(CommBuffer, bytes_per_blockelement * pc, MPI_BYTE, readTask, TAG_PDATA,
                                             MYMPI_COMM_WORLD, &status);
                                }

                                if (ThisTask == task)
                                {
                                    empty_read_buffer(blocknr, offset, pc, type, offset_gas, offset_stars, offset_bhs);
                                    // Now updating the offsets for the different particle types after (partially)
                                    // reading a block
                                    offset += pc;
                                    if (type == 0)
                                    {
                                        offset_gas += pc;
                                    }
                                    if (type == 4)
                                    {
                                        offset_stars += pc;
                                    }
                                    if (type == 5)
                                    {
                                        offset_bhs += pc;
                                    }
                                }

                                n_for_this_task -= pc;
                            } while (n_for_this_task > 0);
                        }
                    }
                }

                if (ThisTask == readTask)
                {
                    if (blocknr != IO_DMHSML && blocknr != IO_DMDENSITY && blocknr != IO_DMVELDISP)
                        if (All.ICFormat == 1 || All.ICFormat == 2)
                        {
                            SKIP2;

#ifdef GM_MUPPI
                            if (blocknr == IO_FB_EOUT || blocknr == IO_FB_EREC || blocknr == IO_FB_CLOCK ||
                                blocknr == IO_FB_E_TOT_0 || blocknr == IO_FB_TDYN || blocknr == IO_FB_TCOOL ||
                                blocknr == IO_FB_TSTARTMP || blocknr == IO_FB_EKINREC)
                            {
                                fd = fd_muppi_back;
                                if (FdMuppi != 0x0)
                                {
                                    fclose(FdMuppi);
                                }
                            }
#endif // GM_MUPPI

                            swap_Nbyte((char *)&blksize1, 1, 4);
                            swap_Nbyte((char *)&blksize2, 1, 4);

                            if (blksize1 != blksize2)
                            {
                                VERBOSE_ALL(0, "incorrect block-sizes detected! ");
                                VERBOSE_ALL(0, "Task=%d   blocknr=%d  blksize1=%u  blksize2=%u ", ThisTask, bnr,
                                            blksize1, blksize2);
                                VERBOSE_ALL(0, "nread = %llu ", (long long unsigned int)(nread));
                                if (blocknr == IO_ID)
                                {
                                    VERBOSE_ALL(0, "Possible mismatch of 32bit and 64bit ID's in IC file and GADGET "
                                                   "compilation ! ");
                                }
                                ENDRUN("Error in block-sizes.");
                            }
                        }
                }
            }
        }
    }

    // Now updating the current number of read particles of the different species
    for (int type = 0; type < 6; type++)
    {
        unsigned int n_in_file = header.npart[type];
        unsigned int n_for_this_task = n_in_file / ntask;

        if ((ThisTask - readTask) < (long int)(n_in_file % ntask))
        {
            n_for_this_task++;
        }

        NumPart += n_for_this_task;

        if (type == 0)
        {
            N_gas += n_for_this_task;
        }
#ifdef LT_STELLAREVOLUTION
        if (type == 4)
        {
            N_stars += n_for_this_task;
        }
#endif // LT_STELLAREVOLUTION
#ifdef CS_MODEL
        if (type == 4)
        {
            N_stars += n_for_this_task;
        }
#endif // CS_MODEL
#ifdef BLACK_HOLES
        if (type == 5)
        {
            N_BHs += n_for_this_task;
        }
#endif // BLACK_HOLES
    }

    if (ThisTask == readTask)
    {
        if (All.ICFormat == 1 || All.ICFormat == 2)
        {
            fclose(fd);
        }
#ifdef HAVE_HDF5
        if (All.ICFormat == 3)
        {
            for (int type = 5; type >= 0; type--)
            {
                if (header.npart[type] > 0)
                {
                    H5Gclose(hdf5_grp[type]);
                }
            }
            H5Fclose(hdf5_file);
        }
#endif // HAVE_HDF5
    }
}

/**
 * @brief Find the number of files a snapshot is distributed on
 *
 * This function determines on how many files a given snapshot is distributed.
 *
 * @param fname Filename of the snapshot
 */
int find_files(char *fname)
{
    FILE *fd;
    char buf[200], buf1[200];
    int dummy;

    sprintf(buf, "%s.%d", fname, 0);
    sprintf(buf1, "%s", fname);

    if (All.ICFormat == 3)
    {
        sprintf(buf, "%s.%d.hdf5", fname, 0);
        sprintf(buf1, "%s.hdf5", fname);
    }

    VERBOSE(2, "Trying to read file %s in format %d ", buf, All.ICFormat);

#ifndef HAVE_HDF5
    ENDRUN_IF(All.ICFormat == 3, "Code wasn't compiled with HDF5 support enabled! ");
#endif // HAVE_HDF5

    header.num_files = 0;

    if (ThisTask == 0)
    {
        if ((fd = fopen(buf, "r")))
        {
            if (All.ICFormat == 1 || All.ICFormat == 2)
            {
                if (All.ICFormat == 2)
                {
                    my_fread(&dummy, sizeof(dummy), 1, fd);
                    swap_file = dummy;
                    my_fread(&dummy, sizeof(dummy), 1, fd);
                    my_fread(&dummy, sizeof(dummy), 1, fd);
                    my_fread(&dummy, sizeof(dummy), 1, fd);
                }

                my_fread(&dummy, sizeof(dummy), 1, fd);
                if (All.ICFormat == 1)
                {
                    if (dummy == 256)
                    {
                        swap_file = 8;
                    }
                    else
                    {
                        swap_file = 1;
                    }
                }
                my_fread(&header, sizeof(header), 1, fd);
                swap_header();

#ifdef PATCH_IO
                VERBOSE(1, "Task %d: WARNING, PATCHING HEADER FOR MagneticumDM simulation !!! ", ThisTask);
                header.mass[2] = header.mass[1];
                header.mass[1] = header.mass[0];
                header.mass[0] = 0;
                header.npart[2] = header.npart[1];
                header.npart[1] = header.npart[0];
                header.npart[0] = 0;
                header.npartTotal[2] = header.npartTotal[1];
                header.npartTotal[1] = header.npartTotal[0];
                header.npartTotal[0] = 0;
                header.npartTotalHighWord[2] = header.npartTotalHighWord[1];
                header.npartTotalHighWord[1] = header.npartTotalHighWord[0];
                header.npartTotalHighWord[0] = 0;
#endif // PATCH_IO
                my_fread(&dummy, sizeof(dummy), 1, fd);
            }
            fclose(fd);

#ifdef HAVE_HDF5
            if (All.ICFormat == 3)
            {
                read_header_attributes_in_hdf5(buf);
            }
#endif // HAVE_HDF5
        }
    }

    MPI_Bcast(&swap_file, 1, MPI_INT, 0, MYMPI_COMM_WORLD);
    MPI_Bcast(&header, sizeof(header), MPI_BYTE, 0, MYMPI_COMM_WORLD);

    if (header.num_files > 0)
    {
        return header.num_files;
    }

    if (ThisTask == 0)
    {
        if ((fd = fopen(buf1, "r")))
        {
            if (All.ICFormat == 1 || All.ICFormat == 2)
            {
                if (All.ICFormat == 2)
                {
                    my_fread(&dummy, sizeof(dummy), 1, fd);
                    swap_file = dummy;
                    my_fread(&dummy, sizeof(dummy), 1, fd);
                    my_fread(&dummy, sizeof(dummy), 1, fd);
                    my_fread(&dummy, sizeof(dummy), 1, fd);
                }

                my_fread(&dummy, sizeof(dummy), 1, fd);
                if (All.ICFormat == 1)
                {
                    if (dummy == 256)
                    {
                        swap_file = 8;
                    }
                    else
                    {
                        swap_file = 1;
                    }
                }
                my_fread(&header, sizeof(header), 1, fd);
                swap_header();

#ifdef PATCH_IO
                VERBOSE(2, "Task %d: WARNING, PATCHING HEADER FOR MagneticumDM simulation !!! ", ThisTask);
                header.mass[2] = header.mass[1];
                header.mass[1] = header.mass[0];
                header.mass[0] = 0;
                header.npart[2] = header.npart[1];
                header.npart[1] = header.npart[0];
                header.npart[0] = 0;
                header.npartTotal[2] = header.npartTotal[1];
                header.npartTotal[1] = header.npartTotal[0];
                header.npartTotal[0] = 0;
                header.npartTotalHighWord[2] = header.npartTotalHighWord[1];
                header.npartTotalHighWord[1] = header.npartTotalHighWord[0];
                header.npartTotalHighWord[0] = 0;
#endif // PATCH_IO
                my_fread(&dummy, sizeof(dummy), 1, fd);
            }
            fclose(fd);

#ifdef HAVE_HDF5
            if (All.ICFormat == 3)
            {
                read_header_attributes_in_hdf5(buf1);
            }
#endif // HAVE_HDF5
            header.num_files = 1;
        }
    }

    MPI_Bcast(&swap_file, 1, MPI_INT, 0, MYMPI_COMM_WORLD);
    MPI_Bcast(&header, sizeof(header), MPI_BYTE, 0, MYMPI_COMM_WORLD);

    if (header.num_files > 0)
    {
        return header.num_files;
    }

    VERBOSE(0, "\nCan't find initial conditions file.");
    VERBOSE(0, "neither as '%s'\nnor as '%s' ", buf, buf1);

    ENDRUN("Failed to read initial conditions file.");
    return 0;
}

/**
 * @brief Distribute files to processors
 *
 * This function assigns a certain number of files to processors, such that
 * each processor is exactly assigned to one file, and the number of cpus per
 * file is as homogenous as possible. The number of files may at most be
 * equal to the number of processors.
 *
 * @param nfiles Number of files to distribute
 * @param firstfile First file number
 * @param firsttask First task number
 * @param lasttask Last task number
 * @param filenr Pointer to the file number assigned to the current task
 * @param master Pointer to the master task number
 * @param last Pointer to the last task number
 */
void distribute_file(int nfiles, int firstfile, int firsttask, int lasttask, int *filenr, int *master, int *last)
{

    if (nfiles > 1)
    {
        int ntask = lasttask - firsttask + 1;

        int filesleft = (int)((((double)(ntask / 2)) / ntask) * nfiles);
        if (filesleft <= 0)
        {
            filesleft = 1;
        }
        if (filesleft >= nfiles)
        {
            filesleft = nfiles - 1;
        }

        int filesright = nfiles - filesleft;

        int tasksleft = ntask / 2;
        distribute_file(filesleft, firstfile, firsttask, firsttask + tasksleft - 1, filenr, master, last);
        distribute_file(filesright, firstfile + filesleft, firsttask + tasksleft, lasttask, filenr, master, last);
    }
    else
    {
        if (ThisTask >= firsttask && ThisTask <= lasttask)
        {
            *filenr = firstfile;
            *master = firsttask;
            *last = lasttask;
        }
    }
}

#ifdef HAVE_HDF5
/**
 * @brief Read header attributes in HDF5 format
 *
 * This function reads the header attributes from an HDF5 file.
 *
 * @param fname Filename of the HDF5 file
 */
void read_header_attributes_in_hdf5(char *fname)
{
    hid_t hdf5_file, hdf5_headergrp, hdf5_attribute;

    hdf5_file = H5Fopen(fname, H5F_ACC_RDONLY, H5P_DEFAULT);

    hdf5_headergrp = H5Gopen2(hdf5_file, "/Header", H5P_DEFAULT);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_ThisFile");
    H5Aread(hdf5_attribute, H5T_NATIVE_INT, header.npart);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_Total");
    H5Aread(hdf5_attribute, H5T_NATIVE_UINT, header.npartTotal);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_Total_HighWord");
    H5Aread(hdf5_attribute, H5T_NATIVE_UINT, header.npartTotalHighWord);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "MassTable");
    H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, header.mass);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Time");
    H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &header.time);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "BoxSize");
    H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &header.BoxSize);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumFilesPerSnapshot");
    H5Aread(hdf5_attribute, H5T_NATIVE_INT, &header.num_files);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Flag_IC_Info");
    H5Aread(hdf5_attribute, H5T_NATIVE_INT, &header.flag_ic_info);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Flag_DoublePrecision");
    H5Aread(hdf5_attribute, H5T_NATIVE_INT, &header.flag_doubleprecision);
    H5Aclose(hdf5_attribute);

    H5Gclose(hdf5_headergrp);
    H5Fclose(hdf5_file);
}
#endif // HAVE_HDF5

/**
 * @brief Swap endianess of data
 *
 * This function swaps the endianess of a given data array.
 *
 * @param data Pointer to the data
 * @param n Number of elements to swap
 * @param m Size of single element to swap
 *
 * @note: int,float = 4, double = 8
 */
void swap_Nbyte(char *data, int n, int m)
{
    char old_data[16];

    if (swap_file != 8)
    {
        for (int j = 0; j < n; j++)
        {
            memcpy(&old_data[0], &data[j * m], m);
            for (int i = 0; i < m; i++)
            {
                data[j * m + i] = old_data[m - i - 1];
            }
        }
    }
}

/**
 * @brief Swap header endianess
 *
 * This function swaps the endianess of the header.
 */
void swap_header()
{
    swap_Nbyte((char *)&header.npart, 6, 4);
    swap_Nbyte((char *)&header.mass, 6, 8);
    swap_Nbyte((char *)&header.time, 1, 8);
    swap_Nbyte((char *)&header.redshift, 1, 8);
    swap_Nbyte((char *)&header.flag_sfr, 1, 4);
    swap_Nbyte((char *)&header.flag_feedback, 1, 4);
    swap_Nbyte((char *)&header.npartTotal, 6, 4);
    swap_Nbyte((char *)&header.flag_cooling, 1, 4);
    swap_Nbyte((char *)&header.num_files, 1, 4);
    swap_Nbyte((char *)&header.BoxSize, 1, 8);
    swap_Nbyte((char *)&header.Omega0, 1, 8);
    swap_Nbyte((char *)&header.OmegaLambda, 1, 8);
    swap_Nbyte((char *)&header.HubbleParam, 1, 8);
    swap_Nbyte((char *)&header.flag_stellarage, 1, 4);
    swap_Nbyte((char *)&header.flag_metals, 1, 4);
    swap_Nbyte((char *)&header.npartTotalHighWord, 6, 4);
    swap_Nbyte((char *)&header.flag_entropy_instead_u, 1, 4);
    swap_Nbyte((char *)&header.flag_doubleprecision, 1, 4);
    swap_Nbyte((char *)&header.flag_ic_info, 1, 4);
    swap_Nbyte((char *)&header.lpt_scalingfactor, 1, 4);
}

/**
 * @brief Find a block in a snapshot file
 *
 * This function searches for a block in a snapshot file.
 *
 * @param label 4 byte identifier for block
 * @param fd File handle
 */
void find_block(char *label, FILE *fd)
{
    unsigned int blocksize = 0, blksize;
    char blocklabel[5] = {"    "};

#define FBSKIP                                                                                                         \
    {                                                                                                                  \
        my_fread(&blksize, sizeof(int), 1, fd);                                                                        \
    }

    rewind(fd);

#ifdef LT_TRACK_CONTRIBUTES
    int blcksize;
    if (strcmp(label, "TRCK") == 0)
    {
        fread(&blcksize, sizeof(int), 1, fd);
        blcksize += sizeof(int);
        fseeko(fd, blcksize, SEEK_CUR);
    }
#endif // LT_TRACK_CONTRIBUTES

    while (!feof(fd) && blocksize == 0)
    {
        FBSKIP;
        swap_file = blksize;
        swap_Nbyte((char *)&blksize, 1, 4);

        if (blksize != 8)
        {
            ENDRUN_ANY("Incorrect Format (blksize=%u)!\n", blksize);
        }
        else
        {
            my_fread(blocklabel, 4 * sizeof(char), 1, fd);
            my_fread(&blocksize, sizeof(int), 1, fd);
            swap_Nbyte((char *)&blocksize, 1, 4);

            /*
               VERBOSE_ALL(2,"Searching <%c%c%c%c>, found Block <%s> with %d bytes\n",
               label[0],label[1],label[2],label[3],blocklabel,blocksize);
             */
            FBSKIP;
            if (strncmp(label, blocklabel, 4) != 0)
            {
                fseeko(fd, blocksize, 1);
                blocksize = 0;
            }
        }
    }
    if (feof(fd))
    {
        ENDRUN("Block '%c%c%c%c' not found ! ", label[0], label[1], label[2], label[3]);
    }
}
