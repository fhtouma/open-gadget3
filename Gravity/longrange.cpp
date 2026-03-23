/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief Driver routines for computation of long-range gravitational PM force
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

#include "../CodeBase/allvars.hpp"
#include "../CodeBase/proto.hpp"

#ifdef PMGRID

/**
 * @brief Call initialisation of periodic or/and non-periodic FFT routines.
 *
 * Driver routine to call initializiation of periodic or/and non-periodic FFT
 * routines.
 */
void long_range_init(void)
{
    pm_init();
}

/**
 * @brief Initializes the region size for long-range force calculation.
 *
 * This function initializes the region size for long-range force calculation,
 * taking into account periodic boundary conditions if enabled.
 * It also sets up the non-periodic kernel if required.
 */
void long_range_init_regionsize(void)
{
#ifdef PERIODIC
    if (RestartFlag != 1)
    {
        pm_init_regionsize();
    }
#ifdef PLACEHIGHRESREGION
    pm_setup_nonperiodic_kernel();
#endif // PLACEHIGHRESREGION
#else // PERIODIC
    if (RestartFlag != 1)
    {
        pm_init_regionsize();
    }
    pm_setup_nonperiodic_kernel();
#endif // PERIODIC
}

/**
 * @brief Computes long-range forces.
 *
 * This function computes long-range forces, initializing gravitational potential
 * and acceleration contributions for each particle. Depending on the compilation
 * flags and system configuration, it handles periodic boundary boundary conditions,
 * evaluate gravitational potential, and apply additional cosmological factors.
 */
void long_range_force(void)
{
    TIMER_PUSH(1, "PM");
    TIMER_PUSH(1, "PM_PREP");
#ifdef _OPENMP
#pragma omp parallel for
#endif // _OPENMP
    for (int ii = 0; ii < NumPart; ii++)
    {
        P[ii].GravPM[0] = P[ii].GravPM[1] = P[ii].GravPM[2] = 0;
#ifdef EVALPOTENTIAL
        P[ii].PM_Potential = 0;
#endif // EVALPOTENTIAL
    }
    TIMER_POP(1, "PM_PREP");

#ifdef NOGRAVITY
    return;
#endif // NOGRAVITY

    int i;
#ifdef PERIODIC
    TIMER_PUSH(1, "PM_2");
    i = pmforce(2);
    TIMER_POP(1, "PM_2");
#ifdef PLACEHIGHRESREGION
    TIMER_PUSH(1, "PM_1");
    i = pmforce(1);
    if (i == 1) /* this is returned if a particle lied outside allowed range */
    {
        TIMER_POPPUSH(1, "PM_1", "PM_PREP");
        pm_init_regionsize();
        pm_setup_nonperiodic_kernel();
        TIMER_POPPUSH(1, "PM_PREP", "PM_1");
        /* try again */
        i = pmforce(1);
    }
    TIMER_POP(1, "PM_1");
    ENDRUN_IF(i == 1, "Error in long_range_force: pmforce failed");

#endif // PLACEHIGHRESREGION
#else // PERIODIC
    TIMER_PUSH(1, "PM_0");
    i = pmforce(0);

    if (i == 1) /* this is returned if a particle lied outside allowed range */
    {
        TIMER_POPPUSH(1, "PM_0", "PM_PREP");
        pm_init_regionsize();
        pm_setup_nonperiodic_kernel();
        TIMER_POPPUSH(1, "PM_PREP", "PM_0");
        /* try again */
        i = pmforce(0);
    }
    TIMER_POP(1, "PM_0");

    ENDRUN_IF(i == 1, "Error in long_range_force: pmforce failed");

#ifdef PLACEHIGHRESREGION
    TIMER_PUSH(1, "PM_1");
    i = pmforce(1);
    TIMER_POP(1, "PM_1");
    if (i == 1) /* this is returned if a particle lied outside allowed range */
    {
        TIMER_PUSH(1, "PM_PREP");
        pm_init_regionsize();
        pm_setup_nonperiodic_kernel();
        /* try again */
#ifdef _OPENMP
#pragma omp parallel for
#endif // _OPENMP
        for (int ii = 0; ii < NumPart; ii++)
        {
            P[ii].GravPM[0] = P[ii].GravPM[1] = P[ii].GravPM[2] = 0;
        }
        TIMER_POPPUSH(1, "PM_PREP", "PM_0_1");
        i = pmforce(0) + pmforce(1);
        TIMER_POP(1, "PM_0_1");
    }

    ENDRUN_IF(i != 1, "Error in long_range_force: pmforce failed");

#endif // PLACEHIGHRESREGION
#endif // PERIODIC

#ifndef PERIODIC
    if (All.ComovingIntegrationOn)
    {
        TIMER_PUSH(1, "PM_COMPUTE_LAMBDA1");
        double fac = 0.5 * All.Hubble * All.Hubble * All.Omega0;

#ifdef _OPENMP
#pragma omp parallel for
#endif // _OPENMP
        for (int ii = 0; ii < NumPart; ii++)
        {
            for (int j = 0; j < 3; j++)
            {
                P[ii].GravPM[j] += fac * P[ii].Pos[j];
            }
        }
        TIMER_POP(1, "PM_COMPUTE_LAMBDA1");
    }

    /* Finally, the following factor allows a computation of cosmological simulation
       with vacuum energy in physical coordinates */

    if (All.ComovingIntegrationOn == 0)
    {
        TIMER_PUSH(1, "PM_COMPUTE_LAMBDA2");
        double fac = All.OmegaLambda * All.Hubble * All.Hubble;

#ifdef _OPENMP
#pragma omp parallel for
#endif // _OPENMP
        for (int ii = 0; ii < NumPart; ii++)
        {
            for (int j = 0; j < 3; j++)
            {
                P[ii].GravPM[j] += fac * P[ii].Pos[j];
            }
        }
        TIMER_POP(1, "PM_COMPUTE_LAMBDA2");
    }
#endif // PERIODIC

    TIMER_POP(1, "PM");
}
#endif // PMGRID
