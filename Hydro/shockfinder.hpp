/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief Header file for the shock finder.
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

#ifndef SHOCKFINDER_HPP
#define SHOCKFINDER_HPP

#include "../CodeBase/allvars.hpp"

#ifdef SHOCKFINDER
#ifdef ACC_INCLUDE_HYDRA
/**
 * @brief Calculates upstream and downstream quantities related to shock finding using OpenACC.
 *
 * This function computes the upstream and downstream quantities relevant for shock finding based on the provided local
 * information, kernel properties, and particle data. It projects the kernel extent onto the shock normal and evaluates
 * various quantities such as mass-weighted velocities, densities, pressures, and sound speeds for particles located
 * upstream and downstream of the shock. Additionally, it calculates Alfven velocities and shock obliquities if enabled
 * by compilation flags.
 *
 * @param local Pointer to the local hydrodynamic data of the target particle.
 * @param out Pointer to the output structure where the computed quantities will be stored.
 * @param kernel Pointer to the kernel properties used for smoothing.
 * @param j Index of the particle for which upstream and downstream quantities are computed.
 * @param P Array of gravity walk data for particles.
 * @param SphP Array of hydrodynamic data for particles.
 */
void shockfinder_calculate_up_and_downstream_quantities_openacc(struct hydrodata_in *local, struct hydrodata_out *out,
                                                                struct kernel_hydra *kernel, int j,
                                                                struct gravity_walkdata *P, struct hydrodata_in *SphP)
#else // ACC_INCLUDE_HYDRA
/**
 * @brief Calculates upstream and downstream quantities related to shock finding.
 *
 * This function computes the upstream and downstream quantities relevant for shock finding based on the provided local
 * information, kernel properties, and particle data. It projects the kernel extent onto the shock normal and evaluates
 * various quantities such as mass-weighted velocities, densities, pressures, and sound speeds for particles located
 * upstream and downstream of the shock. Additionally, it calculates Alfven velocities and shock obliquities if enabled
 * by compilation flags.
 *
 * @param local Pointer to the local hydrodynamic data of the target particle.
 * @param out Pointer to the output structure where the computed quantities will be stored.
 * @param kernel Pointer to the kernel properties used for smoothing.
 * @param j Index of the particle for which upstream and downstream quantities are computed.
 */
static inline void shockfinder_calculate_up_and_downstream_quantities(struct hydrodata_in *local,
                                                                      struct hydrodata_out *out,
                                                                      struct kernel_hydra *kernel, int j)
#endif // ACC_INCLUDE_HYDRA
{
    // project kernel extent onto shock normal
    MyAtLeastDouble Shock_X1_r =
        kernel->dx * local->Shock_N1[0] + kernel->dy * local->Shock_N1[1] + kernel->dz * local->Shock_N1[2];

    MyAtLeastDouble hinv, hinv3, hinv4; // inverse hsml^1, ^3, ^4
    kernel_hinv(local->Hsml, &hinv, &hinv3, &hinv4);

    MyAtLeastDouble u = fabs(1.0 - fabs(Shock_X1_r * hinv));
    if (u < 1.0)
    {
        MyAtLeastDouble wk_i, dwk_i;
        kernel_main(u, hinv3, hinv4, &wk_i, &dwk_i, -1);
        // mass of particle j times inverse kernel weight
        MyAtLeastDouble mj_wki = P[j].Mass * wk_i;

        // inverted kernel weight
        u = sqrt(kernel->r2 - Shock_X1_r * Shock_X1_r) * hinv;
        kernel_main(u, hinv3, hinv4, &wk_i, &dwk_i, -1);
        mj_wki *= P[j].Mass * wk_i;

#ifdef MAGNETIC
        // compute Alfven velocity squared
        MyAtLeastDouble v_alfven2 = (SphP[j].BPred[0] * SphP[j].BPred[0] + SphP[j].BPred[1] * SphP[j].BPred[1] +
                                     SphP[j].BPred[2] * SphP[j].BPred[2]) *
                                    mu0_inv / SphP[j].Density;
#endif // MAGNETIC

        // upstream quantities
        if (Shock_X1_r < 0)
        {
            out->Shock_Up_V1[0] += mj_wki * SphP[j].VelPred[0];
            out->Shock_Up_V1[1] += mj_wki * SphP[j].VelPred[1];
            out->Shock_Up_V1[2] += mj_wki * SphP[j].VelPred[2];
            out->Shock_Up_Rho += mj_wki * SphP[j].Density;
            out->Shock_Up_Weight += mj_wki;
            out->Shock_Up_Pressure += mj_wki * SphP[j].Pressure;

            // sound speed squared
#ifndef LMB_SPECTRAL_CRs
            MyAtLeastDouble shock_up_signal2 = GAMMA * SphP[j].Pressure / SphP[j].Density;
#else // LMB_SPECTRAL_CRs
            MyAtLeastDouble shock_up_signal2 =
                (GAMMA * (SphP[j].Pressure - (SphP[j].CRpPressure + SphP[j].CRePressure)) +
                 All.CR_Gamma * (SphP[j].CRpPressure + SphP[j].CRePressure)) /
                SphP[j].Density;

            // upstream CR pressure
            out->Shock_Up_CRp_Pressure += mj_wki * SphP[j].CRpPressure;
            out->Shock_Up_CRe_Pressure += mj_wki * SphP[j].CRePressure;
            out->Shock_Up_Thermal_Pressure += mj_wki * (SphP[j].Pressure - (SphP[j].CRpPressure + SphP[j].CRePressure));

#endif // LMB_SPECTRAL_CRs

            // assign contribution of particle j to local sound speed
            out->Shock_Up_Signal += mj_wki * sqrt(shock_up_signal2);

#ifdef MAGNETIC
            // Upstream Alfven speed needed to get Alfven Mach number
            out->Shock_Up_Alfven += mj_wki * sqrt(v_alfven2);

            // compute contribution of particle j to local shock obliquity via the cosine similarity
            out->Shock_Obliquity +=
                mj_wki * acos(fabs((SphP[j].BPred[0] * local->Shock_N1[0] + SphP[j].BPred[1] * local->Shock_N1[1] +
                                    SphP[j].BPred[2] * local->Shock_N1[2]) /
                                   sqrt(SphP[j].BPred[0] * SphP[j].BPred[0] + SphP[j].BPred[1] * SphP[j].BPred[1] +
                                        SphP[j].BPred[2] * SphP[j].BPred[2])));
#endif // MAGNETIC
        }
        // downstream quantities
        else
        {
            out->Shock_Down_V1[0] += mj_wki * SphP[j].VelPred[0];
            out->Shock_Down_V1[1] += mj_wki * SphP[j].VelPred[1];
            out->Shock_Down_V1[2] += mj_wki * SphP[j].VelPred[2];
            out->Shock_Down_Rho += mj_wki * SphP[j].Density;
            out->Shock_Down_Weight += mj_wki;
            out->Shock_Down_Pressure += mj_wki * SphP[j].Pressure;

#ifdef LMB_CRs_CALCULATE_P_INJ
            MyAtLeastDouble a3inv = 1.0;
            if (All.ComovingIntegrationOn)
                a3inv = 1.0 / (All.Time * All.Time * All.Time);

            // to compute the injection momentum for DSA we need the temperature in the downstream
            MyAtLeastDouble fr = 0.76;
            MyAtLeastDouble yhelium = (1.0 - fr) / (4.0 * fr);
            MyAtLeastDouble mean_mol_weight = (1.0 + 4.0 * yhelium) / (1.0 + 3.0 * yhelium + 1.0);
            out->Shock_Down_Temperature += mj_wki * SphP[j].EntropyPred * pow(SphP[j].Density * a3inv, GAMMA_MINUS1) *
                                           PROTONMASS * mean_mol_weight / BOLTZMANN * All.UnitEnergy_in_cgs /
                                           All.UnitMass_in_g;
#endif // LMB_CRs_CALCULATE_P_INJ

#ifdef LMB_NLDSA_SLOPE
            // Downstream Alfven speed needed to get correction for NLDSA (Caprioli+20)
            out->Shock_Down_Alfven += mj_wki * sqrt(v_alfven2);
#endif // LMB_NLDSA_SLOPE
        }
    }

#ifndef SHOCKFINDER_SIMPLE
    // Perpendicular to shock normal
    MyAtLeastDouble Shock_X2_r =
        kernel->dx * local->Shock_N2[0] + kernel->dy * local->Shock_N2[1] + kernel->dz * local->Shock_N2[2];

    u = fabs(1.0 - fabs(Shock_X2_r * hinv));
    if (u < 1.0)
    {
        MyAtLeastDouble wk_i, dwk_i;
        kernel_main(u, hinv3, hinv4, &wk_i, &dwk_i, -1);
        MyAtLeastDouble mj_wki = P[j].Mass * wk_i;

        u = sqrt(kernel->r2 - Shock_X2_r * Shock_X2_r) * hinv;
        kernel_main(u, hinv3, hinv4, &wk_i, &dwk_i, -1);
        mj_wki *= P[j].Mass * wk_i;

        if (Shock_X2_r < 0)
        {
            out->Shock_Up_V2[0] += mj_wki * SphP[j].VelPred[0];
            out->Shock_Up_V2[1] += mj_wki * SphP[j].VelPred[1];
            out->Shock_Up_V2[2] += mj_wki * SphP[j].VelPred[2];
            out->Shock_Up_Weight23[0] += mj_wki;
        }
        else
        {
            out->Shock_Down_V2[0] += mj_wki * SphP[j].VelPred[0];
            out->Shock_Down_V2[1] += mj_wki * SphP[j].VelPred[1];
            out->Shock_Down_V2[2] += mj_wki * SphP[j].VelPred[2];
            out->Shock_Down_Weight23[0] += mj_wki;
        }
    }

    /* Perpendicular to shock normal */
    MyAtLeastDouble Shock_X3_r =
        kernel->dx * local->Shock_N3[0] + kernel->dy * local->Shock_N3[1] + kernel->dz * local->Shock_N3[2];

    u = fabs(1.0 - fabs(Shock_X3_r * hinv));
    if (u < 1.0)
    {
        MyAtLeastDouble wk_i, dwk_i;
        kernel_main(u, hinv3, hinv4, &wk_i, &dwk_i, -1);
        MyAtLeastDouble mj_wki = P[j].Mass * wk_i;

        u = sqrt(kernel->r2 - Shock_X3_r * Shock_X3_r) * hinv;
        kernel_main(u, hinv3, hinv4, &wk_i, &dwk_i, -1);
        mj_wki *= P[j].Mass * wk_i;

        if (Shock_X3_r < 0)
        {
            out->Shock_Up_V3[0] += mj_wki * SphP[j].VelPred[0];
            out->Shock_Up_V3[1] += mj_wki * SphP[j].VelPred[1];
            out->Shock_Up_V3[2] += mj_wki * SphP[j].VelPred[2];
            out->Shock_Up_Weight23[1] += mj_wki;
        }
        else
        {
            out->Shock_Down_V3[0] += mj_wki * SphP[j].VelPred[0];
            out->Shock_Down_V3[1] += mj_wki * SphP[j].VelPred[1];
            out->Shock_Down_V3[2] += mj_wki * SphP[j].VelPred[2];
            out->Shock_Down_Weight23[1] += mj_wki;
        }
    }
#endif // SHOCKFINDER_SIMPLE
}

#ifndef ACC_INCLUDE_HYDRA
/**
 * @brief This function initializes the shock properties of the particle.
 * This function applies the weighting of the contributing particles in the kernel,
 * applies filtering to avoid finding "shocks" in shear flows and computes the shock properties
 * from the Rankine-Hugoniot jump conditions.
 */
static inline void shockfinder_calculate_shock_properties(int i)
{
    // apply weights
    SphP[i].Shock_Up_Rho /= SphP[i].Shock_Up_Weight;
    SphP[i].Shock_Down_Rho /= SphP[i].Shock_Down_Weight;
    SphP[i].Shock_Up_Pressure /= SphP[i].Shock_Up_Weight;
    SphP[i].Shock_Down_Pressure /= SphP[i].Shock_Down_Weight;
    SphP[i].Shock_Up_Signal /= SphP[i].Shock_Up_Weight;

#ifdef LMB_SPECTRAL_CRs
    SphP[i].Shock_Up_CRp_Pressure /= SphP[i].Shock_Up_Weight;
    SphP[i].Shock_Up_CRe_Pressure /= SphP[i].Shock_Up_Weight;
    SphP[i].Shock_Up_Thermal_Pressure /= SphP[i].Shock_Up_Weight;
#ifdef LMB_CRs_CALCULATE_P_INJ
    SphP[i].Shock_Down_Temperature /= SphP[i].Shock_Down_Weight;
#endif // LMB_CRs_CALCULATE_P_INJ
#endif // LMB_SPECTRAL_CRs

#ifdef MAGNETIC
    SphP[i].Shock_Obliquity /= SphP[i].Shock_Up_Weight;
    SphP[i].Shock_Up_Alfven /= SphP[i].Shock_Up_Weight;
#ifdef LMB_NLDSA_SLOPE
    SphP[i].Shock_Down_Alfven /= SphP[i].Shock_Down_Weight;
#endif // LMB_NLDSA_SLOPE
#endif // MAGNETIC

    // upstream velocity projected onto the shock normal
    MyAtLeastDouble Shock_Up_V1 =
        (SphP[i].Shock_Up_V1[0] * SphP[i].Shock_N1[0] + SphP[i].Shock_Up_V1[1] * SphP[i].Shock_N1[1] +
         SphP[i].Shock_Up_V1[2] * SphP[i].Shock_N1[2]) /
        SphP[i].Shock_Up_Weight;

    // downstream velocity projected onto the shock normal
    MyAtLeastDouble Shock_Down_V1 =
        (SphP[i].Shock_Down_V1[0] * SphP[i].Shock_N1[0] + SphP[i].Shock_Down_V1[1] * SphP[i].Shock_N1[1] +
         SphP[i].Shock_Down_V1[2] * SphP[i].Shock_N1[2]) /
        SphP[i].Shock_Down_Weight;

    // up-/downstream velocity jump within the kernel
    MyAtLeastDouble Shock_Veldiv1 = Shock_Down_V1 - Shock_Up_V1;

    // initialize properties as 0
    SphP[i].Shock_Mach = 0.0;
    SphP[i].Shock_Speed = 0.0;
    SphP[i].Shock_Compress = 1.0;

    // check if velocity jump is positive along the shock normal
    if (Shock_Veldiv1 > 0)
    {
#ifndef SHOCKFINDER_SIMPLE
        MyAtLeastDouble Shock_Up_V2 =
            (SphP[i].Shock_Up_V2[0] * SphP[i].Shock_N2[0] + SphP[i].Shock_Up_V2[1] * SphP[i].Shock_N2[1] +
             SphP[i].Shock_Up_V2[2] * SphP[i].Shock_N2[2]) /
            SphP[i].Shock_Up_Weight23[0];

        MyAtLeastDouble Shock_Down_V2 =
            (SphP[i].Shock_Down_V2[0] * SphP[i].Shock_N2[0] + SphP[i].Shock_Down_V2[1] * SphP[i].Shock_N2[1] +
             SphP[i].Shock_Down_V2[2] * SphP[i].Shock_N2[2]) /
            SphP[i].Shock_Down_Weight23[0];

        MyAtLeastDouble Shock_Up_V3 =
            (SphP[i].Shock_Up_V3[0] * SphP[i].Shock_N3[0] + SphP[i].Shock_Up_V3[1] * SphP[i].Shock_N3[1] +
             SphP[i].Shock_Up_V3[2] * SphP[i].Shock_N3[2]) /
            SphP[i].Shock_Up_Weight23[1];

        MyAtLeastDouble Shock_Down_V3 =
            (SphP[i].Shock_Down_V3[0] * SphP[i].Shock_N3[0] + SphP[i].Shock_Down_V3[1] * SphP[i].Shock_N3[1] +
             SphP[i].Shock_Down_V3[2] * SphP[i].Shock_N3[2]) /
            SphP[i].Shock_Down_Weight23[1];

        // shock speed perpendicular to shock normal
        MyAtLeastDouble Shock_Veldiv2 = fabs(Shock_Down_V2 - Shock_Up_V2);
        MyAtLeastDouble Shock_Veldiv3 = fabs(Shock_Down_V3 - Shock_Up_V3);

        if (Shock_Veldiv1 > 2.0 * Shock_Veldiv2)
        {
            if (Shock_Veldiv1 > 2.0 * Shock_Veldiv3)
            {
#endif // SHOCKFINDER_SIMPLE
                if (SphP[i].Shock_Down_Pressure > 1.05 * SphP[i].Shock_Up_Pressure)
                {
                    if (Shock_Veldiv1 > 0.025 * (Shock_Down_V1 + Shock_Up_V1))
                    {
                        SphP[i].Shock_Compress = SphP[i].Shock_Down_Rho / SphP[i].Shock_Up_Rho;

                        if (SphP[i].Shock_Compress < 1.0)
                        {
                            SphP[i].Shock_Compress = 1.0;
                        }

                        if (SphP[i].Shock_Compress > 1.05)
                        {
                            MyAtLeastDouble Shock_Compress = 1.0 - 1.0 / SphP[i].Shock_Compress;
                            if (SphP[i].DivVel < 0)
                            {
                                MyAtLeastDouble shock_f =
                                    fabs(SphP[i].DivVel) / (fabs(SphP[i].DivVel) + fabs(SphP[i].CurlVel));
                                if (shock_f > 0.9)
                                {
                                    SphP[i].Shock_Speed = Shock_Veldiv1 / Shock_Compress;
                                    SphP[i].Shock_Mach = SphP[i].Shock_Speed / SphP[i].Shock_Up_Signal;
#ifdef MAGNETIC
                                    // Computes the Alfvén Mach number as: M_A = v_s / v_A
                                    SphP[i].Shock_Mach_Alfven = SphP[i].Shock_Speed / SphP[i].Shock_Up_Alfven;

#endif // MAGNETIC
                                } // if (shock_f > 0.9)
                            } // if (SphP[i].DivVel < 0)
                        } // if (SphP[i].Shock_Compress > 1.05)
                    } // if (Shock_Veldiv1 > 0.025 * (Shock_Down_V1 + Shock_Up_V1))
                } // if (SphP[i].Shock_Down_Pressure > 1.05 * SphP[i].Shock_Up_Pressure)
#ifndef SHOCKFINDER_SIMPLE
            } // if (Shock_Veldiv1 > 2.0 * Shock_Veldiv3)
        } // if (Shock_Veldiv1 > 2.0 * Shock_Veldiv2)
#endif // SHOCKFINDER_SIMPLE
    } // if (Shock_Veldiv1 > 0)
}
#endif // ACC_INCLUDE_HYDRA

#endif // SHOCKFINDER

#endif // SHOCKFINDER_HPP
