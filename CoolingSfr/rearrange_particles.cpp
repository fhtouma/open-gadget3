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
#include "../CodeBase/allvars.hpp"
#include "../CodeBase/proto.hpp"

#if defined(SFR) || defined(BLACK_HOLES) || defined(FG_MAKE_OUTSIDE_HIGHRES_DM) || defined(FG_MAKE_MAXVEL_DM)
/* Rearange the sequence of particles specifically for cases where stars have been converted from gas particles. */
void rearrange_particle_sequence(void)
{
    int flag = 0;

#if defined(SFR) || defined(FG_MAKE_OUTSIDE_HIGHRES_DM) || defined(FG_MAKE_MAXVEL_DM) || defined(PB_INITIALIZE_BH_PART)
    if (Particles_converted)
    {
        N_gas -= Particles_converted;
        Particles_converted = 0;

        for (int i = 0; i < N_gas; i++)
        {
            if (P[i].Type != 0)
            {
                int j;
                for (j = N_gas; j < NumPart; j++)
                {
                    if (P[j].Type == 0)
                    {
                        break;
                    }
                }

                ENDRUN_IF(j >= NumPart, "Particle that should be converted has index beyond total particle number. "
                                        "This should not happen.");

#ifdef LT_STELLAREVOLUTION
                if (P[i].Type == 4)
                {
                    MetP[P[i].pt.MetID].PID = j;
                }
#endif // LT_STELLAREVOLUTION

#ifdef BLACK_HOLES
                if (P[i].Type == 5)
                {
                    BHP[P[i].pt.BHID].PID = j;
                }
#endif // BLACK_HOLES
#ifdef CS_MODEL
                if ((P[j].Type & 4) == 4)
                {
                    printf("Repointing star %d\n", (int)P[j].ID);
                    STP(j).PID = j;
                }
#endif // CS_MODEL

                struct particle_data psave = P[i];
                P[i] = P[j];
                SphP[i] = SphP[j];
                P[j] = psave;
            }
        }
        flag = 1;
    }
#endif // defined(SFR) || defined(FG_MAKE_OUTSIDE_HIGHRES_DM) || defined(FG_MAKE_MAXVEL_DM)

#ifdef BLACK_HOLES
    int count_elim = 0;
    int count_gaselim = 0;

    for (int i = 0; i < NumPart; i++)
    {
        if (P[i].Mass == 0)
        {
            TimeBinCount[P[i].TimeBin]--;

            if (TimeBinActive[P[i].TimeBin])
            {
                NumForceUpdate--;
            }

            if (P[i].Type == 0)
            {
                TimeBinCountSph[P[i].TimeBin]--;

                P[i] = P[N_gas - 1];
                SphP[i] = SphP[N_gas - 1];

                P[N_gas - 1] = P[NumPart - 1];
#ifdef LT_STELLAREVOLUTION
                if (P[N_gas - 1].Type == 4)
                    MetP[P[N_gas - 1].pt.MetID].PID = N_gas - 1;
#endif // LT_STELLAREVOLUTION
#ifdef CS_MODEL
                if (P[N_gas - 1].Type == 4) /* Have a star to re-point */
                    STP(N_gas - 1).PID = N_gas - 1;
#endif // CS_MODEL
                if (P[N_gas - 1].Type == 5)
                {
                    BHP[P[N_gas - 1].pt.BHID].PID = N_gas - 1;
                }
                N_gas--;

                count_gaselim++;
            }
#if defined(GM_MUPPI) || defined(LT_STELLAREVOLUTION)
            else if (P[i].Type == 4)
            {
                int j = P[i].pt.MetID;
                MetP[j] = MetP[N_stars - 1];
                P[MetP[j].PID].pt.MetID = j;
                N_stars--;

                P[i] = P[NumPart - 1];

                if (P[i].Type == 4)
                    MetP[P[i].pt.MetID].PID = i;

                if (P[i].Type == 5)
                    BHP[P[i].pt.BHID].PID = i;
            }
#endif // defined(GM_MUPPI) || defined(LT_STELLAREVOLUTION)
            else if (P[i].Type == 5)
            {
                int j = P[i].pt.BHID;
                BHP[j] = BHP[N_BHs - 1];
                P[BHP[j].PID].pt.BHID = j;
                N_BHs--;

                P[i] = P[NumPart - 1];

#if defined(GM_MUPPI) || defined(LT_STELLAREVOLUTION)
                if (P[i].Type == 4)
                    MetP[P[i].pt.MetID].PID = i;
#endif // defined(GM_MUPPI) || defined(LT_STELLAREVOLUTION)

                if (P[i].Type == 5)
                {
                    BHP[P[i].pt.BHID].PID = i;
                }
            }
            else
            {
                P[i] = P[NumPart - 1];

#if defined(GM_MUPPI) || defined(LT_STELLAREVOLUTION)
                if (P[i].Type == 4)
                    MetP[P[i].pt.MetID].PID = i;

                if (P[i].Type == 5)
                    BHP[P[i].pt.BHID].PID = i;
#endif // defined(GM_MUPPI) || defined(LT_STELLAREVOLUTION)
            }

            NumPart--;
            i--;

            count_elim++;
        }
    }

    int tot_elim, tot_gaselim;
    MPI_Allreduce(&count_elim, &tot_elim, 1, MPI_INT, MPI_SUM, MYMPI_COMM_WORLD);
    MPI_Allreduce(&count_gaselim, &tot_gaselim, 1, MPI_INT, MPI_SUM, MYMPI_COMM_WORLD);

    if (count_elim)
    {
        flag = 1;
    }

    VERBOSE(2, "Blackholes: Eliminated %d gas particles and merged away %d black holes.", tot_gaselim,
            tot_elim - tot_gaselim);

    All.TotNumPart -= tot_elim;
    All.TotN_gas -= tot_gaselim;
    All.TotBHs -= tot_elim - tot_gaselim;
#endif // BLACK_HOLES

#if defined(BLACK_HOLES) && (defined(GM_MUPPI) || defined(LT_STELLAREVOLUTION))
#if !defined(DO_NOT_SPLIT_OVERMASSIVE_GAS)
    int NumGasSplitted = 0;
    MyAtLeastDouble massGasPart = All.massDMpart * All.OmegaBaryon / (All.Omega0 - All.OmegaBaryon);
    for (int i = 0; i < N_gas; i++)
    {
        assert(P[i].Type == 0);
        assert(P[i].Mass > 0);

        if (P[i].Mass > massGasPart * 2)
        {
            assert(P[N_gas + NumGasSplitted].Type > 0);

            P[NumPart + NumGasSplitted] = P[N_gas + NumGasSplitted];

            if (P[NumPart + NumGasSplitted].Type == 4)
                MetP[P[NumPart + NumGasSplitted].pt.MetID].PID = NumPart + NumGasSplitted;

            if (P[NumPart + NumGasSplitted].Type == 5)
                BHP[P[NumPart + NumGasSplitted].pt.BHID].PID = NumPart + NumGasSplitted;

            P[i].Mass /= 2;
            SphP[i].MassRes /= 2;
            SphP[i].EgyRes /= 2;
            for (int k = 0; k < LT_NMetP; k++)
                SphP[i].Metals[k] /= 2;

            P[N_gas + NumGasSplitted] = P[i];
            SphP[N_gas + NumGasSplitted] = SphP[i];
            P[N_gas + NumGasSplitted].ID += All.TotNumPart;
            SPHP(N_gas + NumGasSplitted, wakeup) = TIMEBINS;
            NumGasSplitted++;
        }
    }
    NumPart += NumGasSplitted;
    N_gas += NumGasSplitted;

    int tot_split;
    MPI_Allreduce(&NumGasSplitted, &tot_split, 1, MPI_INT, MPI_SUM, MYMPI_COMM_WORLD);

    VERBOSE(2, "Split Gas in re-arrange: Splitted %d gas particles ...", tot_split);

    All.TotNumPart += tot_split;
    All.TotN_gas += tot_split;

    if (NumGasSplitted > 0)
    {
        flag = 1;
    }

#endif // !DO_NOT_SPLIT_OVERMASSIVE_GAS
#endif // BLACK_HOLES) && (GM_MUPPI || LT_STELLAREVOLUTION)

    int flag_sum;
    MPI_Allreduce(&flag, &flag_sum, 1, MPI_INT, MPI_SUM, MYMPI_COMM_WORLD);

    if (flag_sum)
    {
        reconstruct_timebins();
    }
}
#endif // defined(SFR) || defined(BLACK_HOLES) || defined(FG_MAKE_OUTSIDE_HIGHRES_DM) || defined(FG_MAKE_MAXVEL_DM)
