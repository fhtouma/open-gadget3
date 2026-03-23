/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief Driver routines to carry out gravitational force computation.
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
#if defined(CS_MODEL) && defined(CS_DECOUPLING)
#include "../CoolingSfr/cs_model/cs_metals.h"
#endif // CS_MODEL && CS_DECOUPLING

#ifdef DEBUG_PARTICLE_GRAVITY_ACCELERATION
/**
 * @brief Debug the properties of a specific particle.
 *
 * This function debugs the properties of a particle with a specific ID. If the ID matches
 * the value defined in the configuration, the properties of the particle, such as its gravitational
 * acceleration, cost total, and other relevant information, are printed.
 *
 * @param Costtotal The total cost associated with the particle.
 */
void debug_particle(double Costtotal)
{
    /* for instance: add in Config.sh: DEBUG_PARTICLE_GRAVITY_ACCELERATION=717 and the particle 717 will be tracked */
    {
        int PARTICELLONA, mycounter;
        for (PARTICELLONA = 0; PARTICELLONA < NumPart; PARTICELLONA++)
        {
            if (P[PARTICELLONA].ID == DEBUG_PARTICLE_GRAVITY_ACCELERATION)
            {
                VERBOSE_ALL(2,
                            "\n\t Debug:true, Time:%f, Task:%d, ID=%d, Acc:[%lg,%lg,%lg], CostTotal:%e, P.GravCost:%e, "
                            "NActivePart:%d ",
                            All.Time, ThisTask, DEBUG_PARTICLE_GRAVITY_ACCELERATION, P[PARTICELLONA].g.dGravAccel[0],
                            P[PARTICELLONA].g.dGravAccel[1], P[PARTICELLONA].g.dGravAccel[2], Costtotal,
                            P[PARTICELLONA].GravCost[TakeLevel], NActivePart);
            }
        }
    }
}
#endif // DEBUG_PARTICLE_GRAVITY_ACCELERATION

/**
 * @brief This routine computes the gravitational forces for all active particles.
 *
 * This routine computes the accelerations for all active particles.  First, the gravitational forces are
 * computed. This also reconstructs the tree, if needed, otherwise the drift/kick operations have updated the
 * tree to make it fullu usable at the current time.
 *
 * If gas particles are presented, the `interior' of the local domain is determined. This region is guaranteed
 * to contain only particles local to the processor. This information will be used to reduce communication in
 * the hydro part.  The density for active SPH particles is computed next. If the number of neighbours should
 * be outside the allowed bounds, it will be readjusted by the function ensure_neighbours(), and for those
 * particle, the densities are recomputed accordingly. Finally, the hydrodynamical forces are added.
 */
void compute_grav_accelerations(void)
{
    VERBOSE(1, "ACCEL: Start force computation...");

#ifdef PMGRID
    if (All.PM_Ti_endstep == All.Ti_Current)
    {
        long_range_force();
    }
#endif // PMGRID

#ifdef ACC_RUN
    on_beginning_of_timestep();
#endif // ACC_RUN

#ifndef ONLY_PM
    gravity_tree(); /* computes gravity accel. on CPU */
#ifdef DEBUG_PARTICLE_GRAVITY_ACCELERATION
    debug_particle(0);
#endif // DEBUG_PARTICLE_GRAVITY_ACCELERATION

    /* For the first timestep, we redo it
     * to allow usage of relative opening
     * criterion for consistent accuracy.
     */
    if (All.ErrTolTheta == 0 && All.Ti_Current == 0)
    {
        gravity_tree(); /* computes gravity accel. */
#ifdef DEBUG_PARTICLE_GRAVITY_ACCELERATION
        debug_particle(0);
#endif // DEBUG_PARTICLE_GRAVITY_ACCELERATION
    }
#endif // ONLY_PM

    if (All.Ti_Current == 0 && RestartFlag == 0 && header.flag_ic_info == FLAG_SECOND_ORDER_ICS)
    {
        second_order_ics(); /* produces the actual ICs from the special second order IC file */
    }

#ifdef FORCETEST
    gravity_forcetest();
#endif // FORCETEST

    VERBOSE(1, "ACCEL: force computation done.");
}

/**
 * @brief Compute densities for various particle types.
 *
 * This function computes densities for different types of particles.
 * It includes computations such as calculating the smoothing length (hsml), density,
 * pressure, and other related quantities for the particles. Depending on compilation
 * flags and simulation parameters, specific computations may be included or excluded.
 *
 * The function also handles specific computations for gas particles, such as marking
 * star particles affected by supernovae (if enabled), computing smoothed values,
 * and performing supernova and dust evolution calculations. Additionally, it handles
 * specific computations for axion dark matter particles if enabled.
 */
void compute_densities(void)
{
#if (defined(mSIDM) || defined(mIDM)) && !defined(ADAPTGRAVSOFT)
    VERBOSE(2, "Start density computation for PartType == 1\n");
    scatter::pt1_density(); /* compute hsml for PartType==1, used for mSIDM */
    scatter::pt1_force_update_hmax();
#endif // (defined(mSIDM) || defined(mIDM)) && !defined(ADAPTGRAVSOFT)

    if (All.TotN_gas > 0)
    {
#ifdef CS_MODEL
#if defined(CS_SNI) || defined(CS_SNII) || defined(CS_AGB) || defined(CS_RSNIA)
        cs_flag_SN_starparticles(); /* mark SNI star particles */
#endif
#ifdef CS_DECOUPLING
        cs_copy_densities();
        cs_find_low_density_tail();
#endif
#endif
#ifndef DO_NOT_USE_NEW_HSML_AND_GRADIENTS
        VERBOSE(1, "HYDRO: start hsml computation...");
        find_hsml(); /* computes hsml for all particles, computes density and pressure for SPH */
        VERBOSE(1, "HYDRO: start gradients computation...");
        compute_unified_gradients(); /* computes gradients and other additional values, density for stars and BHs */
#else // DO_NOT_USE_NEW_HSML_AND_GRADIENTS
        VERBOSE(1, "HYDRO: start density computation...");
        density(); /* computes density, and pressure */
#endif // DO_NOT_USE_NEW_HSML_AND_GRADIENTS
        VERBOSE(1, "HYDRO: hsml/gradients/density done.");

#if (defined(LT_SMOOTH_Z) || defined(LT_SMOOTH_XCLD) || defined(LT_TRACK_WINDS)) || defined(GM_DMVELS) ||              \
    (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO != HYDRO_MFM))
        {
            TIMER_PUSH(1, "SMOOTHING");
            smoothed_values();
            TIMER_POP(1, "SMOOTHING");
        }
#endif // ( defined(LT_SMOOTH_Z) || defined(LT_SMOOTH_XCLD) ||
       // defined(LT_TRACK_WINDS) ) || defined(GM_DMVELS) || (defined(DIVBCLEANING_DEDNER) && (GADGET_HYDRO !=
       // HYDRO_MFM))

#ifdef LT_STELLAREVOLUTION
        {
            VERBOSE(1, "SFR: start supernovae computation...");

            evolve_SN();
        }
#endif // LT_STELLAREVOLUTION

#ifdef GL_CR_DUST
        {
            VERBOSE(1, "DUST: start dust computation...");

            TIMER_PUSH(1, "DUST_EVOLVE");
            evolve_dust();
            TIMER_POP(1, "DUST_EVOLVE");
        }
#endif // GL_CR_DUST

#ifdef SNIA_HEATING
        {
            VERBOSE(1, "SFR: start snIa heating...");

            TIMER_PUSH(1, "SNIA_HEAT");
            snIa_heating();
            TIMER_POP(1, "SNIA_HEAT");
        }
#endif // SNIA_HEATING
    }

#ifdef AXION_DM
    if (All.TotN_axion > 0)
    {
        VERBOSE(1, "Start axion density computation: first cycle...");
        ax_density(0);
        VERBOSE(1, "Start axion density computation: second cycle...");
        // MN: MPI_BARRIER
        ax_density(1);
    }
#endif // AXION_DM
}

#if GADGET_HYDRO == HYDRO_SPH || GADGET_HYDRO == HYDRO_PESPH
/**
 * @brief Compute hydrodynamic accelerations for gas particles.
 *
 * This function computes hydrodynamic accelerations for gas particles.
 * It first checks if there are any gas particles present. If gas particles exist, it performs
 * various computations related to hydrodynamics, including updating smoothing lengths in the
 * tree, adding hydrodynamical accelerations, and computing the rate of change of specific
 * internal energy (du/dt).
 *
 * Additionally, if wake-up procedures are enabled, it processes wake-up events for gas particles.
 * If the simulation includes wind tunnel physics, it sets injection accelerations accordingly.
 *
 * If axion dark matter particles are present in the simulation, it also computes hydrodynamic
 * accelerations specific to axion particles.
 */
void compute_hydro_accelerations(void)
{
    TIMER_PUSH(1, "HYDRO_ACCEL");

    if (All.TotN_gas > 0)
    {
        VERBOSE(1, "HYDRO: start hydro-force computation...");

        /* it's not needed to exit the GPU data region:
         * force update hmax do not change any array size, we can just
         * update Nodes_base on hydra if we need to go on GPU
    #ifdef ACC
            on_end_of_timestep();
    #endif // ACC
        */
        force_update_hmax(); /* update smoothing lengths in tree */

        /*
    #ifdef ACC
            on_beginning_of_timestep();
    #endif // ACC
        */
        hydro_force(); /* adds hydrodynamical accelerations  and computes du/dt  */

        if (WAKEUP > 0)
        {
            process_wake_ups_new();
        }

        VERBOSE(1, "HYDRO: hydro-force computation done.");
    }

#ifdef AXION_DM
    if (All.TotN_axion > 0)
    {
        VERBOSE(2, "Start axion hydro-force computation...\n");

        ax_force_update_hmax(); /* update smoothing lengths in tree */
        ax_hydro_force(); /* adds hydrodynamical accelerations  and computes du/dt  */

        VERBOSE(2, "hydro axion force computation done.\n");
    }
#endif // AXION_DM

    TIMER_POP(1, "HYDRO_ACCEL");
}

#elif GADGET_HYDRO == HYDRO_MFM
/**
 * @brief Compute fluxes for gas particles.
 *
 * This function computes fluxes for gas particles. It first checks if there
 * are any gas particles present. If gas particles exist, it computes Godunov fluxes.
 *
 * Additionally, if wake-up procedures are enabled, it processes wake-up events for gas particles.
 */
void compute_fluxes(void)
{
    TIMER_PUSH(1, "MFM_FLUXES");

    if (All.TotN_gas > 0)
    {
        VERBOSE(2, "Start flux computation...\n");
        mfm_fluxes(); // computes godunov fluxes
        VERBOSE(2, "flux computation done.\n");
    }

    if (WAKEUP > 0)
    {
        process_wake_ups_new();
    }

    TIMER_POP(1, "MFM_FLUXES");
}

/**
 * @brief Compute slope limiters for gas particles.
 *
 * This function computes slope limiters for gas particles. It first checks
 * if there are any gas particles present. If gas particles exist, it computes slope limiter terms.
 */
void compute_limiters(void)
{
    TIMER_PUSH(1, "MFM_LIMITERS");

    if (All.TotN_gas > 0)
    {
        VERBOSE(2, "Start slope limiter computation...\n");
        mfm_limiters(); // computes slope limiter terms
        VERBOSE(2, "slope limiter computation done.\n");
    }

    TIMER_POP(1, "MFM_LIMITERS");
}
#endif // GADGET_HYDRO == HYDRO_MFM
