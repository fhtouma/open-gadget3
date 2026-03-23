/**
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief produce actual ICs from special 2nd order lpt ICs
 *
 * @author GADGET-development team, led by Volker Springel and Klaus Dolag.
 *
 * @copyright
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
#include <gsl/gsl_math.h>

#include "../CodeBase/allvars.hpp"
#include "../CodeBase/proto.hpp"

/**
 * @brief Calculate the function F1(omega) for a given scale factor.
 *
 * This function calculates the function F1(omega) for a given scale factor 'a' using cosmological parameters.
 *
 * @param a The scale factor.
 * @return The value of F1(omega) for the given scale factor.
 */
double F1_Omega(double a)
{
    double omega_a = All.Omega0 / (All.Omega0 + a * OMEGAK + a * a * a * All.OmegaLambda + OMEGAR / a);
    return pow(omega_a, 5.0 / 9);
}

/**
 * @brief Calculate the function F2(omega) for a given scale factor.
 *
 * This function calculates the function F2(omega) for a given scale factor 'a' using cosmological parameters.
 *
 * @param a The scale factor.
 * @return The value of F2(omega) for the given scale factor.
 */
double F2_Omega(double a)
{
    double omega_a;
    omega_a = All.Omega0 /
              (All.Omega0 + a * (1 - All.Omega0 - All.OmegaLambda - OMEGAR) + a * a * a * All.OmegaLambda + OMEGAR / a);
    return 2.0 * pow(omega_a, 6.0 / 11);
}

/**
 * @brief Generate initial conditions using second-order Lagrangian Perturbation Theory (2LPT).
 *
 * This function generates initial conditions for the simulation using second-order Lagrangian Perturbation Theory
 * (2LPT). It calculates the displacements and velocity corrections for each particle based on the Zeldovich
 * approximation and 2LPT.
 */
void second_order_ics(void)
{
    VERBOSE(2, "\nNow producing ICs based on 2nd-order LPT \n");

    double a = All.TimeBegin;
    double hubble = hubble_function(a);
    double fac1 = 1.0 / (a * a * hubble * F1_Omega(a)); /* this factor converts the Zeldovich peculiar velocity
                               (expressed as  a^2*dX/dt  to comoving displacement */
    double fac2 = header.lpt_scalingfactor;
    double fac3 = fac2 * a * a * hubble * F2_Omega(a);

    VERBOSE(2, "fac1=%g  fac2=%g  fac3=%g ", fac1, fac2, fac3);

    for (int i = 0; i < NumPart; i++)
    {
        for (int j = 0; j < 3; j++)
        {
            P[i].Pos[j] += fac1 * P[i].Vel[j]; /* Zeldovich displacement */
        }

#ifdef PMGRID
        for (int j = 0; j < 3; j++)
        {
            P[i].Pos[j] += fac2 * (P[i].GravPM[j] + P[i].GravAccel[j]); /* second order lpt displacement */
        }

        for (int j = 0; j < 3; j++)
        {
            P[i].Vel[j] += fac3 * (P[i].GravPM[j] + P[i].GravAccel[j]); /* second order lpt velocity correction */
        }
#else // PMGRID
        for (int j = 0; j < 3; j++)
        {
            P[i].Pos[j] += fac2 * (P[i].GravAccel[j]); /* second order lpt displacement */
        }

        for (int j = 0; j < 3; j++)
        {
            P[i].Vel[j] += fac3 * (P[i].GravAccel[j]); /* second order lpt velocity correction */
        }
#endif // PMGRID
    }

    /* now set the masses correctly */
    for (int i = 0; i < NumPart; i++)
    {
        P[i].Mass = P[i].OldAcc;

        if (All.MassTable[P[i].Type] != 0)
        {
            P[i].Mass = All.MassTable[P[i].Type];
        }
    }

    if (All.ComovingIntegrationOn)
    {
        if (All.PeriodicBoundariesOn == 1)
        {
            check_omega(); /* check again whether we have plausible mass density */
        }
    }

    /* recompute long range force */

    All.DoDynamicUpdate = 1;

    domain_Decomposition(1, 0); /* redo domain decomposition because particles may have shifted */

#ifdef PMGRID
    long_range_force();
#endif // PMGRID

    gravity_tree();

    for (int i = 0; i < NumPart; i++)
    {
        double ax, ay, az;
#ifdef PMGRID
        ax = (P[i].GravAccel[0] + P[i].GravPM[0]) / All.GravityConstantInternal;
        ay = (P[i].GravAccel[1] + P[i].GravPM[1]) / All.GravityConstantInternal;
        az = (P[i].GravAccel[2] + P[i].GravPM[2]) / All.GravityConstantInternal;
#else // PMGRID
        ax = P[i].GravAccel[0] / All.GravityConstantInternal;
        ay = P[i].GravAccel[1] / All.GravityConstantInternal;
        az = P[i].GravAccel[2] / All.GravityConstantInternal;
#endif // PMGRID
        P[i].OldAcc = sqrt(ax * ax + ay * ay + az * az);
    }

    if (All.ErrTolTheta == 0)
    {
        /* Using the relative opening criterion */
        gravity_tree();
    }
}
