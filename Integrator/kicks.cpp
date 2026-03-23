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

#ifdef GM_MUPPI
#include "../CoolingSfr/Muppi/muppi.h"
#include "../CoolingSfr/Muppi/muppi_proto.h"
/* #include "../CoolingSfr/Muppi/muppi_kicks.h" GM: to be implemented */
#endif // GM_MUPPI

#ifdef PMGRID
/**
 * @brief Apply long-range gravitational kick to collisionless particles.
 *
 * This function applies a long-range gravitational kick to collisionless particles. The kick is
 * calculated over the time interval from `tstart` to `tend`. It updates the velocities and momentum of the particles
 * based on the gravitational acceleration they experience from the long-range force.
 *
 * @param tstart Starting integration time.
 * @param tend Ending integration time.
 */
void apply_long_range_kick(integertime tstart, integertime tend)
{
    double dt_gravkick;
    if (All.ComovingIntegrationOn)
    {
        dt_gravkick = get_gravkick_factor(tstart, tend);
    }
    else
    {
        dt_gravkick = (tend - tstart) * All.Timebase_interval;
    }

#ifdef _OPENMP
#pragma omp parallel for
#endif // _OPENMP
    for (int i = 0; i < NumPart; i++)
    {
#ifdef BLACK_HOLES
        if (P[i].Mass > 0)
#endif // BLACK_HOLES
            for (int j = 0; j < 3; j++) /* do the kick, only collisionless particles */
            {
                double dvel = P[i].GravPM[j] * dt_gravkick;
                P[i].Vel[j] += dvel;
                P[i].dp[j] += P[i].Mass * dvel;
            }
#ifdef STATICBRANDT_KICK
        P[i].Vel[0] = -OmegaR(i, BRANDT_MODE) * (P[i].Pos[1] - LONG_Y / 2.);
        P[i].Vel[1] = OmegaR(i, BRANDT_MODE) * (P[i].Pos[0] - LONG_X / 2.);
        P[i].Vel[2] = 0.0;
        P[i].dp[0] = P[i].Vel[0] * P[i].Mass;
        P[i].dp[1] = P[i].Vel[1] * P[i].Mass;
        P[i].dp[2] = P[i].Vel[2] * P[i].Mass;
#endif // STATICBRANDT_KICK
    }
}
#endif // PMGRID

/**
 * @brief Perform the first kick for particle dynamics.
 *
 * This function applies the first half-step kick for particle dynamics, including gravitational and hydrodynamical
 * interactions. It also handles additional physical processes such as long-range gravitational kicks and kinetic energy
 * contributions from specific physical models.
 */
void do_first_halfstep_kick(void)
{
    VERBOSE(3, "Do first halfstep kick.");
    TIMER_PUSH(1, "FIRST_HALF_KICK");

    integertime ti_step, tstart, tend;

#ifdef PMGRID
    if (All.PM_Ti_begstep == All.Ti_Current) /* need to do long-range kick */
    {
        ti_step = All.PM_Ti_endstep - All.PM_Ti_begstep;
        tstart = All.PM_Ti_begstep;
        tend = tstart + ti_step / 2;

        apply_long_range_kick(tstart, tend);
    }
#endif // PMGRID

#ifdef _OPENMP
#pragma omp parallel for private(ti_step, tstart, tend) if (NActivePart > 1000)
    for (int il = 0; il < NActivePart; il++)
    {
        int i = ActiveParticleList[il];
#else // _OPENMP
    for (int i = FirstActiveParticle; i >= 0; i = NextActiveParticle[i])
    {
#endif // _OPENMP

        ti_step = P[i].TimeBin ? (((integertime)1) << P[i].TimeBin) : 0;

        tstart = P[i].Ti_begstep; /* beginning of step */
        tend = P[i].Ti_begstep + ti_step / 2; /* midpoint of step */

#if GADGET_HYDRO == HYDRO_MFM
        if (P[i].Type == type_gas)
        {
            mfm_fluxes_to_code(i, tstart, tend);
        }
#endif // if GADGET_HYDRO == HYDRO_MFM

#ifdef BLACK_HOLES
        if (P[i].Mass > 0)
#endif // BLACK_HOLES
        {
            do_the_kick(i, tstart, tend, P[i].Ti_current);
        }

        /* GM: to be implemented
           all the MUPPI stuff in here will go inside muppi_kinetic(i)
           #ifdef GM_MUPPI
           muppi_kinetic(i);
           #endif

         */

#ifdef GM_MUPPI
        {
            MyAtLeastDouble a3inv, vkick;
            MyAtLeastDouble dx_i, dy_i, dz_i, vrsr_i, dir_i_norm;

            if (All.ComovingIntegrationOn)
            {
                a3inv = 1 / (All.Time * All.Time * All.Time);
            }
            else
            {
                a3inv = 1.0;
            }

            /* THERMAL energy */
            /* note, here flows have already been considered */
            if (P[i].Type == type_gas)
            {
                SphP[i].Entropy += SphP[i].E_rec / /* energy from MP parts */
                                   /* energy to specific energy */
                                   (P[i].Mass - SphP[i].M_sf) *
                                   /* energy to specific energy */
                                   GAMMA_MINUS1 / pow((double)SphP[i].Density * a3inv, GAMMA_MINUS1);
                /* ... to entropy */

                SphP[i].E_rec = 0.0;

                /* MUPPI: */
                /* velocity kick due to KINETIC energy */
                /*
                   ENERGY scheme
                   ALL energy (summed as a scalar) is given in the direction corresponding to the weighted average of
                   vector sum of directions j-i. The weight is the kinetic energy. */

                if (SphP[i].E_kin > 0.0)
                {
                    vkick = sqrt(2.0 * SphP[i].E_kin / P[i].Mass);
                    if (All.ComovingIntegrationOn)
                        vkick *= All.Time;

                    dx_i = -SphP[i].GradDens[0];
                    dy_i = -SphP[i].GradDens[1];
                    dz_i = -SphP[i].GradDens[2];

                    dir_i_norm = SphP[i].GradDens[0] * SphP[i].GradDens[0] + SphP[i].GradDens[1] * SphP[i].GradDens[1] +
                                 SphP[i].GradDens[2] * SphP[i].GradDens[2]; /* milena */

                    vrsr_i = sqrt(dir_i_norm);

                    SphP[i].xkin = (dx_i / vrsr_i); /* milena */
                    SphP[i].ykin = (dy_i / vrsr_i);
                    SphP[i].zkin = (dz_i / vrsr_i);

#ifdef MV_GM_STELLAR_KIN_FB2_OUTPUT
                    if (vkick / All.Time > 5000.0)
                    {
                        VERBOSE_ALL(2, "   V in kicks.c  time: %f   vkick: %e part ID: %llu  hsml: %f     Temp: %e",
                                    All.Time, vkick / All.Time, (unsigned long long)P[i].ID, P[i].Hsml,
                                    SphP[i].Temperature);
                    }

                    fprintf(FdWind, "%g   %f %f %f   %f %f %f   %e   %e %e %e   %llu   %e %e   %e %e %e   %e\n",
                            All.Time, P[i].Pos[0], P[i].Pos[0], P[i].Pos[2], P[i].Vel[0], P[i].Vel[1], P[i].Vel[2],
                            P[i].Mass, SphP[i].Density, SphP[i].Pressure, SphP[i].Temperature,
                            (unsigned long long)P[i].ID, vkick / All.Time, SphP[i].E_kin, SphP[i].xkin, SphP[i].ykin,
                            SphP[i].zkin, SphP[i].DelayTime);
                    fflush(FdWind);
#endif // MV_GM_STELLAR_KIN_FB2_OUTPUT

                    /* do the kick! ENERGY */
                    P[i].Vel[0] += vkick * SphP[i].xkin;
                    P[i].Vel[1] += vkick * SphP[i].ykin;
                    P[i].Vel[2] += vkick * SphP[i].zkin;
                    SphP[i].VelPred[0] += vkick * SphP[i].xkin;
                    SphP[i].VelPred[1] += vkick * SphP[i].ykin;
                    SphP[i].VelPred[2] += vkick * SphP[i].zkin;

                    SphP[i].Ekin_rec[0] += vkick * SphP[i].xkin;
                    SphP[i].Ekin_rec[1] += vkick * SphP[i].ykin;
                    SphP[i].Ekin_rec[2] += vkick * SphP[i].zkin;
                }
                SphP[i].E_kin = 0.0;
                SphP[i].xkin = 0.0;
                SphP[i].ykin = 0.0;
                SphP[i].zkin = 0.0;
            }
        }
#endif // GM_MUPPI
    } /* closes for(il=0... */

    TIMER_POP(1, "FIRST_HALF_KICK");
}

/**
 * @brief Perform the second kick for particle dynamics.
 *
 * This function applies the second half-step kick for particle dynamics, including gravitational and hydrodynamical
 * interactions. It also handles additional physical processes such as long-range gravitational kicks and kinetic energy
 * contributions from specific physical models.
 */
void do_second_halfstep_kick(void)
{
    VERBOSE(3, "Do second halfstep kick.");
    TIMER_PUSH(1, "SECOND_HALF_KICK");

    integertime ti_step, tstart, tend;
#ifdef PMGRID
    if (All.PM_Ti_endstep == All.Ti_Current) /* need to do long-range kick */
    {
        ti_step = All.PM_Ti_endstep - All.PM_Ti_begstep;
        tstart = All.PM_Ti_begstep + ti_step / 2;
        tend = tstart + ti_step / 2;

        apply_long_range_kick(tstart, tend);
    }
#endif // PMGRID

#ifdef _OPENMP
#pragma omp parallel for private(ti_step, tstart, tend)
    for (int il = 0; il < NActivePart; il++)
    {
        int i = ActiveParticleList[il];
#else // _OPENMP
    for (int i = FirstActiveParticle; i >= 0; i = NextActiveParticle[i])
    {
#endif // _OPENMP
        ti_step = P[i].TimeBin ? (((integertime)1) << P[i].TimeBin) : 0;
        tstart = P[i].Ti_begstep + ti_step / 2; /* midpoint of step */
        tend = P[i].Ti_begstep + ti_step; /* end of step */

#if GADGET_HYDRO == HYDRO_MFM
        if (P[i].Type == type_gas)
        {
            mfm_fluxes_to_code(i, tstart, tend);
        }
#endif // if GADGET_HYDRO == HYDRO_MFM

#ifdef BLACK_HOLES
        if (P[i].Mass > 0)
#endif // BLACK_HOLES
            do_the_kick(i, tstart, tend, P[i].Ti_current);

        /* after completion of a full step, set the predication values of SPH quantities
         * to the current values. They will then predicted along in drift operations
         */

        if (IS_SPH_ALIVE(P[i]))
        {
            SphP[i].Pressure = get_pressure(i);

            for (int j = 0; j < 3; j++)
            {
                SphP[i].VelPred[j] = P[i].Vel[j];
            }

            SphP[i].EntropyPred = SphP[i].Entropy;
#if GADGET_HYDRO == HYDRO_MFM
            SphP[i].InternalEnergyPred = SphP[i].InternalEnergy;
            mfm_synchronize_entropy(i);
#endif // if GADGET_HYDRO == HYDRO_MFM

            set_predicted_sph_quantities_for_extra_physics(i);
        }

#ifdef AXION_DM
        if (P[i].Type == AXION_TYPE)
        {
            for (int j = 0; j < 3; j++)
            {
                APP(i).VelPred[j] = P[i].Vel[j];
            }
#if GAMMA_AXION != 0
            APP(i).EntropyPred = APP(i).Entropy;
            APP(i).Pressure = get_pressure(i);
#endif //  if GAMMA_AXION!=0
        }
#endif // AXION_DM
    } // for

    TIMER_POP(1, "SECOND_HALF_KICK");
}

/**
 * @brief Perform particle kicks for various physical processes.
 *
 * This function computes and applies particle kicks for gravitational, hydrodynamical, and additional physical
 * processes such as magnetic field updates and dust particle interactions.
 *
 * @param i Index of the particle.
 * @param tstart Starting time of the integration.
 * @param tend Ending time of the integration.
 * @param tcurrent Current time of the integration.
 */
void do_the_kick(int i, integertime tstart, integertime tend, integertime tcurrent)
{
    double dt_entr, dt_gravkick, dt_hydrokick;
#ifdef KD_USE_IPOT_FOR_BH_MERGER
    double ascale;
#endif // KD_USE_IPOT_FOR_BH_MERGER
#ifdef AXION_DM
    double dt_ax_hydrokick;
#endif // AXION_DM

    // Compute the time steps for the various physical processes, else set them to the time interval.
    if (All.ComovingIntegrationOn)
    {
        dt_entr = (tend - tstart) * All.Timebase_interval;
        dt_gravkick = get_gravkick_factor(tstart, tend);
        dt_hydrokick = get_hydrokick_factor(tstart, tend);
#ifdef AXION_DM
        dt_ax_hydrokick = get_ax_hydrokick_factor(tstart, tend);
#endif // AXION_DM
#ifdef KD_USE_IPOT_FOR_BH_MERGER
        ascale = All.Time;
#endif // KD_USE_IPOT_FOR_BH_MERGER
    }
    else
    {
        assert(tend >= tstart);
#ifdef AXION_DM
        dt_ax_hydrokick =
#endif // AXION_DM
            dt_entr = dt_gravkick = dt_hydrokick = (tend - tstart) * All.Timebase_interval;
#ifdef KD_USE_IPOT_FOR_BH_MERGER
        ascale = 1;
#endif // KD_USE_IPOT_FOR_BH_MERGER
    }

    /* do the kick */
    double dv[3];
    for (int j = 0; j < 3; j++)
    {
        dv[j] = P[i].GravAccel[j] * dt_gravkick;
#ifdef RELAXOBJECT
        dv[j] -= P[i].Vel[j] * All.RelaxFac * dt_gravkick;
#endif // RELAXOBJECT
        P[i].Vel[j] += dv[j];
        P[i].dp[j] += P[i].Mass * dv[j];
    }
#ifdef KD_USE_IPOT_FOR_BH_MERGER
    if (P[i].IPotential > P[i].Potential / ascale)
    {
        P[i].IPotential = P[i].Potential / ascale;
    }
#endif // KD_USE_IPOT_FOR_BH_MERGER

#ifdef STATICBRANDT_KICK
    P[i].Vel[0] = -OmegaR(i, BRANDT_MODE) * (P[i].Pos[1] - LONG_Y / 2.);
    P[i].Vel[1] = OmegaR(i, BRANDT_MODE) * (P[i].Pos[0] - LONG_X / 2.);
    P[i].Vel[2] = 0.0;
    P[i].dp[0] = P[i].Vel[0] * P[i].Mass;
    P[i].dp[1] = P[i].Vel[1] * P[i].Mass;
    P[i].dp[2] = P[i].Vel[2] * P[i].Mass;
#endif // STATICBRANDT_KICK

    if (P[i].Type == type_gas) /* kick for SPH quantities */
    {
#ifdef SPH_BND_PARTICLES
        if (P[i].ID != 0)
#endif // SPH_BND_PARTICLES
        {
            for (int j = 0; j < 3; j++)
            {
                dv[j] = SphP[i].HydroAccel[j] * dt_hydrokick;
#ifdef RT_RAD_PRESSURE
                dv[j] += SphP[i].RadAccel[j] * dt_hydrokick;
#endif
#ifndef STATICBRANDT_KICK
                P[i].Vel[j] += dv[j];
                P[i].dp[j] += P[i].Mass * dv[j];
#endif // STATICBRANDT_KICK
            }
#ifdef KD_RESTRICT_MAXVEL
            restrict_maxvel(P[i].Vel, i);
#endif // KD_RESTRICT_MAXVEL
#ifdef STATICBRANDT_KICK
            P[i].Vel[0] = -OmegaR(i, BRANDT_MODE) * (P[i].Pos[1] - LONG_Y / 2.);
            P[i].Vel[1] = OmegaR(i, BRANDT_MODE) * (P[i].Pos[0] - LONG_X / 2.);
            P[i].Vel[2] = 0.0;
            P[i].dp[0] = P[i].Vel[0] * P[i].Mass;
            P[i].dp[1] = P[i].Vel[1] * P[i].Mass;
            P[i].dp[2] = P[i].Vel[2] * P[i].Mass;
#endif // STATICBRANDT_KICK

            MyAtLeastDouble dEntr = SphP[i].DtEntropy * dt_entr;
#ifndef GT_DUST
            SphP[i].Entropy = DMAX(SphP[i].Entropy + dEntr, 0.5 * SphP[i].Entropy);
#endif // GT_DUST
#if GADGET_HYDRO == HYDRO_MFM
            MyAtLeastDouble dEner = SphP[i].DtInternalEnergy * dt_entr;
            SphP[i].InternalEnergy = DMAX(SphP[i].InternalEnergy + dEner, 0.5 * SphP[i].InternalEnergy);
            mfm_synchronize_entropy(i);
#endif // if GADGET_HYDRO == HYDRO_MFM

#ifdef JD_RELAX_CLUSTERS
            SphP[i].Entropy = GAMMA_MINUS1 * SphP[i].U / pow(SphP[i].Density, GAMMA_MINUS1);
#endif // JD_RELAX_CLUSTERS
            check_particle_for_temperature_minimum(i);

            do_sph_kick_for_extra_physics(i, tstart, tend, dt_entr);
        }
    }

#ifdef AXION_DM
    if (P[i].Type == AXION_TYPE) /* kick for axion SPH quantities */
    {
#ifdef SPH_BND_PARTICLES
        if (P[i].ID != 0)
#endif // SPH_BND_PARTICLES
        {
            for (int j = 0; j < 3; j++)
            {
                dv[j] = APP(i).HydroAccel[j] * dt_ax_hydrokick;
                P[i].Vel[j] += dv[j];
                P[i].dp[j] += P[i].Mass * dv[j];
            }

#if GAMMA_AXION != 0
            double dEntr = APP(i).DtEntropy * dt_entr;
            APP(i).Entropy = DMAX(APP(i).Entropy + dEntr, 0.5 * APP(i).Entropy);

            // MN check this in case:
            // check_particle_for_temperature_minimum(i);

#endif // #if GAMMA_AXION!=0
        }
    }
#endif // AXION_DM

#ifdef SPHERICAL_BOUNDARY // enforce a boundary at a given radius, that either reflects or stops the particles
    apply_spherical_boundary(i);
#endif // SPHERICAL_BOUNDARY
}

/**
 * @brief Set predicted SPH quantities for extra physics.
 *
 * This function sets predicted SPH quantities for extra physics, such as magnetic field predictions,
 * divergence cleaning predictions, and dust particle predictions.
 *
 * @param i Index of the particle.
 */
void set_predicted_sph_quantities_for_extra_physics(int i)
{
#ifdef MAGNETIC
    for (int j = 0; j < 3; j++)
    {
        SphP[i].BPred[j] = SphP[i].B[j];
#if GADGET_HYDRO == HYDRO_MFM
        SphP[i].BVPred[j] = SphP[i].BV[j];
#endif // GADGET_HYDRO == HYDRO_MFM
    }
#if GADGET_HYDRO == HYDRO_MFM
    mfm_synchronize_bfield(i);
#endif // GADGET_HYDRO == HYDRO_MFM
#endif // MAGNETIC
#if defined(MAGNETIC) && defined(DIVBCLEANING_TRICCO)
    SphP[i].PsiPred = SphP[i].Psi;
#endif // if defined(MAGNETIC) && defined(DIVBCLEANING_TRICCO)
#if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
    SphP[i].PhiPred = SphP[i].Phi;
#endif // if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)

#ifdef GT_DUST
    for (int j = 0; j < 3; j++)
        SphP[i].DeltaVelPred[j] = SphP[i].DeltaVel[j];
    SphP[i].sPred = SphP[i].s;
    SphP[i].InternalEnergySPHPred = SphP[i].InternalEnergySPH;
#endif // GT_DUST
}

/**
 * @brief Perform kicks for extra physics.
 *
 * This function performs sph kicks for extra physics, such as magnetic field updates,
 * divergence cleaning, time-dependent artificial viscosity, time-dependent magnetic dissipation,
 * and chemical abundance updates.
 *
 * @param i Index of the particle.
 * @param tstart Starting time of the integration.
 * @param tend Ending time of the integration.
 * @param dt_entr Time step for entropy update.
 */
void do_sph_kick_for_extra_physics(int i, integertime tstart, integertime tend, double dt_entr)
{
#ifdef MAGNETIC
    double dt_mag;
    if (All.ComovingIntegrationOn)
    {
        dt_mag = get_magkick_factor(tstart, tend);
    }
    else
    {
        dt_mag = (tend - tstart) * All.Timebase_interval;
    }
#endif // MAGNETIC

    for (int j = 0; j < 3; j++)
    {
#ifdef MAGNETIC
        SphP[i].B[j] += SphP[i].DtB[j] * dt_mag;
#if GADGET_HYDRO == HYDRO_MFM
        SphP[i].BV[j] += SphP[i].DtBV[j] * dt_mag;
#endif // GADGET_HYDRO == HYDRO_MFM
#endif // MAGNETIC
    }
#if defined(MAGNETIC) && defined(DIVBCLEANING_TRICCO)
    SphP[i].Psi += SphP[i].DtPsi * dt_mag;
// TODO: Freddy!
// #if GADGET_HYDRO == HYDRO_MFM
// 	SphP[i].Phi *= exp(-dt_mag * get_t_damp_phi_inv(i));
// #endif // GADGET_HYDRO == HYDRO_MFM
#endif // if defined(MAGNETIC) && defined(DIVBCLEANING_TRICCO)
#if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
    SphP[i].Phi += SphP[i].DtPhi * dt_mag;
#if GADGET_HYDRO == HYDRO_MFM
    SphP[i].Phi *= exp(-dt_mag * get_t_damp_phi_inv(i));
#endif // GADGET_HYDRO == HYDRO_MFM
#endif // if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
#ifdef TIME_DEP_ART_VISC
#if (TIME_DEP_ART_VISC == 0) || (TIME_DEP_ART_VISC == 2)
    SphP[i].alpha += SphP[i].Dtalpha * dt_entr;
    SphP[i].alpha = DMIN(SphP[i].alpha, All.ArtBulkViscConst);
    SphP[i].alpha = DMAX(SphP[i].alpha, All.ViscosityAlphaMin);
#endif // (TIME_DEP_ART_VISC == 0) || (TIME_DEP_ART_VISC == 2)
#endif // TIME_DEP_ART_VISC
#ifdef TIME_DEP_MAGN_DISP
#if (TIME_DEP_MAGN_DISP == 0) || (TIME_DEP_MAGN_DISP == 1) || (TIME_DEP_MAGN_DISP == 3)
    SphP[i].Balpha += SphP[i].DtBalpha * dt_entr;
    SphP[i].Balpha = DMIN(SphP[i].Balpha, All.ArtificialMagneticDissipationConstant);
    SphP[i].Balpha = DMAX(SphP[i].Balpha, All.ArtificialMagneticDissipationMin);
#endif // (TIME_DEP_MAGN_DISP == 0) || (TIME_DEP_MAGN_DISP == 1) || (TIME_DEP_MAGN_DISP == 3)
#endif // if TIME_DEP_MAGN_DISP

#ifdef CHEMISTRY
    /* update the chemical abundances for the new density and temperature */
    double a_start = All.TimeBegin * exp(tstart * All.Timebase_interval);
    double a_end = All.TimeBegin * exp(tend * All.Timebase_interval);
    int mode;
    /* time in cosmic expansion parameter */
    compute_abundances(mode = 1, i, a_start, a_end);
#endif // CHEMISTRY
#ifdef GT_DUST
    if (P[i].ID != 0)
    {
        MyFloat dt_dust = (tend - tstart) * All.Timebase_interval;

#if GADGET_HYDRO == HYDRO_SPH
        SphP[i].InternalEnergySPH += dt_dust * SphP[i].DtInternalEnergySPH;
        for (int j = 0; j < 3; j++)
            SphP[i].DeltaVel[j] += dt_dust * SphP[i].DtDeltaVel[j];
        SphP[i].s += SphP[i].Dts * dt_dust;
        SphP[i].StoppingTime =
            fabs(dustfrac(SphP[i].s) * onem_dustfrac(SphP[i].s) * SphP[i].Density / SphP[i].DragCoefficient);

        // Implicit integration for aerodynamic drag
        MyFloat dv2 = 0.;
        for (int j = 0; j < 3; j++)
        {
            dv2 += pow(SphP[i].DeltaVel[j], 2);
            SphP[i].DeltaVel[j] *= exp(-dt_dust / SphP[i].StoppingTime);
        }
        SphP[i].InternalEnergySPH -= 0.5 * dustfrac(SphP[i].s) * dv2 * (exp(-2. * dt_dust / SphP[i].StoppingTime) - 1.);

        SphP[i].Entropy =
            SphP[i].InternalEnergySPH * (GAMMA - 1.) / pow(SphP[i].Density * onem_dustfrac(SphP[i].s), GAMMA - 1.);

#elif GADGET_HYDRO == HYDRO_MFM
        // This is now redundant for MFM, but it will be important to divide SPH and MFM when I'll add multiple grain
        // sizes for MFM
        for (int j = 0; j < 3; j++)
            SphP[i].DeltaVel[j] += dt_dust * SphP[i].DtDeltaVel[j];
        SphP[i].s += SphP[i].Dts * dt_dust;
        SphP[i].StoppingTime =
            fabs(dustfrac(SphP[i].s) * onem_dustfrac(SphP[i].s) * SphP[i].Density / SphP[i].DragCoefficient);

        // Implicit integration for aerodynamic drag
        MyFloat dv2 = 0.;
        for (int j = 0; j < 3; j++)
        {
            dv2 += pow(SphP[i].DeltaVel[j], 2);
            SphP[i].DeltaVel[j] *= exp(-dt_dust / SphP[i].StoppingTime);
        }

        SphP[i].InternalEnergy -= 0.5 * dustfrac(SphP[i].s) * dv2 * (exp(-2. * dt_dust / SphP[i].StoppingTime) - 1.);

#if NUMDIMS == 1
        Vector<NUMDIMS> Wvel(P[i].Vel[0] - dustfrac(SphP[i].s) * SphP[i].DeltaVel[0]);
        Vector<NUMDIMS> Wvel_dust(P[i].Vel[0] + onem_dustfrac(SphP[i].s) * SphP[i].DeltaVel[0]);
#elif NUMDIMS == 2
        Vector<NUMDIMS> Wvel(P[i].Vel[0] - dustfrac(SphP[i].s) * SphP[i].DeltaVel[0]);
        Vector<NUMDIMS> Wvel_dust(P[i].Vel[0] + onem_dustfrac(SphP[i].s) * SphP[i].DeltaVel[0]);
#elif NUMDIMS == 3
        Vector<NUMDIMS> Wvel(P[i].Vel[0] - dustfrac(SphP[i].s) * SphP[i].DeltaVel[0]);
        Vector<NUMDIMS> Wvel_dust(P[i].Vel[0] + onem_dustfrac(SphP[i].s) * SphP[i].DeltaVel[0]);
#endif // NUMDIMS

        SphP[i].Wprim =
            WFluidVector<NUMDIMS>(Wvel, SphP[i].Density * onem_dustfrac(SphP[i].s),
                                  SphP[i].InternalEnergy * SphP[i].Density * onem_dustfrac(SphP[i].s) * (GAMMA - 1.));

        SphP[i].Wprim_dust = WFluidVector<NUMDIMS>(Wvel_dust, SphP[i].Density * dustfrac(SphP[i].s), MyFloat(0.0));
        mfm_synchronize_entropy(i);

#endif // GADGET_HYDRO
    }
#endif // GT_DUST
}

#ifdef SPHERICAL_BOUNDARY // enforce a boundary at a given radius, that either reflects or stops the particles
void apply_spherical_boundary(const int i)
{
    auto &sb = All.spherical_boundary;
    float dist = 0.0;
    for (short loopc = 0; loopc < 3; ++loopc)
    {
        dist += P[i].Pos[loopc] * P[i].Pos[loopc];
    }
    dist = sqrt(dist);
    if (dist > sb.radius)
    {
        float sp = 0.0;
        for (short loopc = 0; loopc < 3; ++loopc)
        {
            sp += P[i].Pos[loopc] * P[i].Vel[loopc];
        }
        if (sp > 0.0) // check whether the particle is heading outwards
        {
            if (sb.type == sb.reflect)
            {
                for (short loopc = 0; loopc < 3; ++loopc)
                {
                    P[i].Vel[loopc] *= -1.0;
                }
            }
            else if (sb.type == sb.stop)
            {
                for (short loopc = 0; loopc < 3; ++loopc)
                {
                    P[i].Vel[loopc] = 0.0;
                }
            }
        }
    }
}
#endif // SPHERICAL_BOUNDARY
