/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief Header file for extra viscosity and artificial conductivity routines.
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

#ifndef VISCOSITY_HPP
#define VISCOSITY_HPP

#include "../CodeBase/allvars.hpp"
#if !(defined ACC_INCLUDE_HYDRA) && defined(ACC_HYDRA) // we reinclude this same file if ACC is active
#include "../OpenACC/gpuallvars_branch.hpp"
#endif // !(defined ACC_INCLUDE_HYDRA) && defined(ACC_HYDRA)

#ifdef TIME_DEP_ART_VISC
#ifndef ACC_INCLUDE_HYDRA

#if TIME_DEP_ART_VISC == 0
/**
 * @brief Evaluates the artificial viscosity for a particle.
 *
 * This function calculates the artificial viscosity for a particle based on its divergence
 * velocity and curl velocity. It computes the sound speed over the smoothing length, and
 * determines the correction factor `f` based on the ratio of the absolute value of the divergence
 * velocity to the sum of the absolute value of the divergence velocity, curl velocity, and a small
 * fraction of the sound speed over the smoothing length. Then, it computes the change in alpha
 * (viscosity parameter) over time using the decay time, maximum signal velocity, smoothing length,
 * and correction factor `f`. If comoving integration is enabled, it adjusts the change in alpha
 * by the Hubble parameter and the square of the cosmic scale factor. Finally, it applies a source
 * term to the change in alpha based on the divergence velocity.
 *
 * @param i Index of the particle for which to evaluate the artificial viscosity.
 * @param fac_mu Factor for artificial viscosity.
 * @param hubble_a Hubble parameter multiplied by the cosmic scale factor.
 */
static inline void eval_art_visc(int i, MyAtLeastDouble hubble_a2)
{
    // #define TRID 334666   // Use this to get some usefull debug outputs
    MyAtLeastDouble cs_h;

#ifndef LMB_SPECTRAL_CRs
    cs_h = sqrt(GAMMA * SphP[i].Pressure / SphP[i].Density) / P[i].Hsml;
#else // LMB_SPECTRAL_CRs
    cs_h = sqrt((GAMMA * (SphP[i].Pressure - (SphP[i].CRpPressure + SphP[i].CRePressure)) +
                 All.CR_Gamma * (SphP[i].CRpPressure + SphP[i].CRePressure)) /
                SphP[i].Density) /
           P[i].Hsml;
#endif // LMB_SPECTRAL_CRs

    // Balsare 1995, Eq. 4 / Dolag+2005, Eq. 5 (4.12.2024: removed the / fac_mu as all shouöd be in code units)
    MyAtLeastDouble f =
        fabs(SphP[i].DivVel) / (fabs(SphP[i].DivVel) + SphP[i].CurlVel + BALSARA_FAC_FOR_CSND_OVER_H * cs_h);

#ifndef NO_NEW_VISC_LIMIT
    MyAtLeastDouble min_div_vel =
        sqrt(SphP[i].VelPred[0] * SphP[i].VelPred[0] + SphP[i].VelPred[1] * SphP[i].VelPred[1] +
             SphP[i].VelPred[2] * SphP[i].VelPred[2]) /
        P[i].Hsml * DIVV_PRECISION_VISC;
#else // NO_NEW_VISC_LIMIT
    MyAtLeastDouble min_div_vel = 0.0;
#endif // NO_NEW_VISC_LIMIT

    MyAtLeastDouble avisc_source = 0;
    if (SphP[i].DivVel < min_div_vel)
    {
        avisc_source = All.ViscSource * f * DMAX(min_div_vel, -SphP[i].DivVel);
    }

    // Dolag+2005, Eq. 9+10
    MyAtLeastDouble avisc_decay =
        (SphP[i].alpha - All.ViscosityAlphaMin) * All.DecayTime * 0.5 * SphP[i].MaxSignalVel / P[i].Hsml;

    // Dolag+2005, Eq. 9
    SphP[i].Dtalpha = (avisc_source - avisc_decay) / hubble_a2;

#ifdef WINDS
    // wind particles should be non-viscous by definition
    if (SphP[i].DelayTime > 0)
    {
        SphP[i].Dtalpha = 0.0;
        SphP[i].alpha = All.ViscosityAlphaMin;
    }
#endif // WINDS

#ifdef TRID
    if (P[i].ID == TRID)
    {
        VERBOSE(1,
                "VISCDEBUG: cs_h=%g f=%g (divv=%g curlv=%g min_div_vel=%g) source/decay=%g/%g (alpha=%g Dtalpha=%g)\n",
                cs_h, f, SphP[i].DivVel, SphP[i].CurlVel, min_div_vel, avisc_source, avisc_decay, SphP[i].alpha,
                SphP[i].Dtalpha);
    }
#endif // TRID
}
#endif // TIME_DEP_ART_VISC == 0

#if (TIME_DEP_ART_VISC == 1) || (TIME_DEP_ART_VISC == 2)

static inline void eval_art_visc(int i, MyAtLeastDouble hubble_a2)
{
    /* We prepare the time-integration for the artificial viscosity as discussed in Beck+16a here. */

    // apply final density division, Beck+16a, Eq. 12
    SphP[i].visc_R /= SphP[i].Density;

    // numerator of Beck+16a, Eq. 14
    MyAtLeastDouble f1 = 2.0 * (1.0 - SphP[i].visc_R) * (1.0 - SphP[i].visc_R) * (1.0 - SphP[i].visc_R) *
                         (1.0 - SphP[i].visc_R) * SphP[i].DivVel;
    // needs to be squared
    f1 *= f1;

    // velicity curl squared in denominator of Beck+16a, Eq. 14
    MyAtLeastDouble f2 = SphP[i].CurlVel * SphP[i].CurlVel;

    // Ratio between strength of shock, to strength of shear, see Beck+16a, Eq. 14
    MyAtLeastDouble xi_i = 0.0;

    // check to be sure we don't divide by 0
    if ((f1 + f2) != 0)
    {
        // Beck+16a, Eq. 14
        xi_i = f1 / (f1 + f2);
    }

    // timestep between last time particle was active and now
    MyAtLeastDouble dt = (P[i].Ti_current - SphP[i].visc_Oldtime) * All.Timebase_interval / hubble_a2;

    // change in divV between the last and this timestep, see Beck+16a, used in Eq. 9+10
    MyAtLeastDouble dtdivv_i = 0.0;
    if (dt > 0)
    {
        dtdivv_i = (SphP[i].DivVel - SphP[i].visc_OldDvel) / dt;
    }

    // store current divV for next timestep
    SphP[i].visc_OldDvel = SphP[i].DivVel;
    SphP[i].visc_Oldtime = P[i].Ti_current;

    // directional shock indicator, Beck+16a, Eq. 13
    MyAtLeastDouble A_i = xi_i * DMAX(-dtdivv_i, (double)0);

    // numerator of Beck+16a, Eq. 15
    MyAtLeastDouble h2A = P[i].Hsml * P[i].Hsml * A_i;

#ifdef ART_VISC_DEBUG
    SphP[i].h2A = h2A;
#endif // ART_VISC_DEBUG

    // Maximum signal velocity, factor 0.5 optional to increase alpha
    MyAtLeastDouble vsig = SphP[i].MaxSignalVel * 0.5;

    // signal velocity squared in denominator of Beck+16a, Eq. 15
    MyAtLeastDouble vsig2 = vsig * vsig;

    // minimum artificial viscosity coefficient
    MyAtLeastDouble alpha_loc;

    // check to avoid division by 0
    if ((f1 + f2) != 0)
    {
        // Beck+16a, Eq. 15
        // (Using prefactor like in the original viscosity to reach ArtBulkViscConst also for weak shocks)
        alpha_loc = All.ViscSource * All.ArtBulkViscConst * h2A / (h2A + vsig2);
        if (alpha_loc < All.ViscosityAlphaMin)
        {
            alpha_loc = All.ViscosityAlphaMin;
        }
        if (alpha_loc > All.ArtBulkViscConst)
        {
            alpha_loc = All.ArtBulkViscConst;
        }
    }
    else
    {
        // fallback: minimum artificial viscosity coefficient
        alpha_loc = All.ViscosityAlphaMin;
    }
    // check if current artificial viscosity coefficient is larger than the minimal one
    if (SphP[i].alpha > alpha_loc)
    {
#if TIME_DEP_ART_VISC == 1
        // Cullen&Dehnen (2010), Eq. 16
        SphP[i].Dtalpha =
            (alpha_loc - SphP[i].alpha) * SphP[i].MaxSignalVel * All.ViscosityDecayLength * 2 / (P[i].Hsml * hubble_a2);
#elif TIME_DEP_ART_VISC == 2
        // Beck+16a, Eq. 16
        SphP[i].Dtalpha = (alpha_loc - SphP[i].alpha) * vsig / (All.ViscosityDecayLength * P[i].Hsml * hubble_a2);
#endif // TIME_DEP_ART_VISC
    }
    else
    {
        // set to minimal artificial viscosity coefficient
        SphP[i].alpha = alpha_loc;
        // enforce no change in alpha
        SphP[i].Dtalpha = 0.0;
    }

#ifdef WINDS
    // wind particles should be non-viscous by definition
    if (SphP[i].DelayTime > 0)
    {
        SphP[i].Dtalpha = 0.0;
        SphP[i].alpha = All.ViscosityAlphaMin;
    }
#endif // WINDS
}
#endif // (TIME_DEP_ART_VISC == 1) || (TIME_DEP_ART_VISC == 2)
#endif // ACC_INCLUDE_HYDRA
#endif // TIME_DEP_ART_VISC

#endif // VISCOSITY_HPP
