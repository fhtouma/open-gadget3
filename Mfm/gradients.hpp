/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares central functions to calculate the MFM gradients.
 *
 * This file declares functions to compute the MFM gradients inside the main
 * gradient loop.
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
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.  IN NO EVENT SHALL
 * THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
 * FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
 * DEALINGS IN THE SOFTWARE.
 */

#include "../CodeBase/allvars.hpp"

#ifndef ACC_INCLUDE_GRADIENTS
/**
 * @brief Computes the second order accurate MFM gradients from the previously evaluated Matrix.
 *
 * This function performs the final step of the MFM gradient calculation.
 *
 * @param i Index of the particle.
 * @param GradStoreOut pointer to (array of) structures that saves some local output variables used only in the gradient
 * loop.
 */
static inline void mfm_gradients_final(int i, grad_store_out *GradStoreOut)
{
#ifdef WINDS
    if (SphP[i].DelayTime <= 0)
#endif // WINDS
    {
        MyAtLeastDouble sqdConditionNumber;
        MyAtLeastDouble det_tmp = SphP[i].Bgrad.GetDeterminant();
        if (std::isnormal(det_tmp) and fabs(det_tmp) > small_float)
        {
            // Matrix has to be inverted to calculate the gradients.
            // Groth+2023 Eq. (29)
            sqdConditionNumber = SphP[i].Bgrad.GetConditionNumberAndInvertMatrix(det_tmp);
            // Check the accuracy of the integral gradients (using the square of the condition number)
        }
        else
        {
            // Matrix is not invertable as it is.
            // ensure the matrix is invertable
            MyAtLeastDouble correction = SphP[i].Bgrad.GetTrace();
            correction = ((correction >= 0) - (correction < 0)) /*as sign, but returning 1 for 0*/ *
                         std::max(1.05 * abs(correction) / NUMDIMS / 1.0e4, 1e-15);

            while (true)
            {
                for (int k = 0; k < NUMDIMS; k++)
                {
                    SphP[i].Bgrad(k, k) += correction;
                }
                det_tmp = SphP[i].Bgrad.GetDeterminant();
                if (std::isnormal(det_tmp) and fabs(det_tmp) >= 1.0e-30)
                {
                    break;
                }
                correction *= 1.2;
            }
            // now invert the corrected matrix
            SphP[i].Bgrad.InvertMatrix(det_tmp);

            sqdConditionNumber = 1e30; // some high number, as we in principle don't want to use it.
        }
        SphP[i].ConditionNumber = sqrt(sqdConditionNumber);

        if (sqdConditionNumber < 1.0e4)
        {
            // If integral gradients are ok, then continue to use to compute gradients
            // compare Groth+2023 Eq. (35)
            for (int var = 0; var < numvar; var++)
            {
                SphP[i].gradW[var] = SphP[i].Bgrad * SphP[i].gradW[var];
#ifdef GT_DUST
                SphP[i].gradW_dust[var] = SphP[i].Bgrad * SphP[i].gradW_dust[var];
#endif // GT_DUST
            }
#ifdef OUTPUT_GRADIENT_ORDER
            SphP[i].GradientOrder = 2.0;
#endif // OUTPUT_GRADIENT_ORDER
        }
        else
        {
            // Otherwise, use less accurate but more stable SPH-like gradients
            for (int var = 0; var < numvar; var++)
            {
                SphP[i].gradW[var] = GradStoreOut[i].gradWSph[var];
            }
#ifdef OUTPUT_GRADIENT_ORDER
            SphP[i].GradientOrder = 1.0;
#endif // OUTPUT_GRADIENT_ORDER
        }
        for (int k = 0; k < numvar; k++)
        { // avoid nan values
            for (int kk = 0; kk < NUMDIMS; kk++)
            {
                if (!std::isnormal(SphP[i].gradW[k][kk]))
                {
                    SphP[i].gradW[k][kk] = (MyFloat)0.0;
#ifdef GT_DUST
                    SphP[i].gradW_dust[k][kk] = (MyFloat)0.0;
#endif // GT_DUST
                }
            }
        }

        // normalize the smoothed velocity by mass
        SphP[i].Vel_smooth /= GradStoreOut[i].neighbour_mass;
    }
}
#endif // ACC_INCLUDE_GRADIENTS

#ifdef ACC_INCLUDE_GRADIENTS
#pragma acc routine
/**
 * @brief Evaluates the MFM gradient matrix with OpenACC support.
 *
 * @param local Reference to the local hydrodynamic data structure.
 * @param kernel Reference to the kernel structure containing smoothing lengths and derivatives.
 * @param j Index of the neighboring particle.
 * @param P Pointer to the gravity walk data structure.
 * @param SphP Pointer to the hydrodynamic data structure of the neighboring particles.
 * @param out Reference to the output hydrodynamic data structure containing the computed gradients.
 */
void mfm_gradients_evaluate_openacc(struct graddata_in &local, struct kernel_density &kernel, int j,
                                    struct gravity_walkdata *P, struct graddata_in *SphP, struct graddata_out &out)
#else // ACC_INCLUDE_GRADIENTS
/**
 * @brief Evaluates the MFM gradient matrix.
 *
 * @param local Reference to the local hydrodynamic data structure.
 * @param kernel Reference to the kernel structure containing smoothing lengths and derivatives.
 * @param j Index of the neighboring particle.
 * @param out Pointer to the output hydrodynamic data structure containing the computed gradients.
 */
static inline void mfm_gradients_evaluate(struct graddata_in &local, struct kernel_density &kernel, int j,
                                          struct graddata_out &out)
#endif // ACC_INCLUDE_GRADIENTS
{
    MyAtLeastDouble c_mfm = 1.0;
#ifdef WINDS
    if ((SphP[j].DelayTime > 0) || (local.DelayTime > 0))
    { /* decouple wind particles */
        c_mfm = 0.0;
    }
#endif // WINDS

    Vector<mfm_numdims> dr;
    dr[0] = -kernel.dx;
    if constexpr (mfm_numdims > 1)
    {
        dr[1] = -kernel.dy;
    }
    if constexpr (mfm_numdims == 3)
    {
        dr[2] = -kernel.dz;
    }
    double wk = kernel.wk * local.Volume;
    double dwk = kernel.dwk * local.Volume; // used for SPH-like gradients
    // calculate the gradient matrix for second order gradients.
    // compare Groth+2023 Eq. (30)
    for (int k = 0; k < NUMDIMS; k++)
    {
        // we use a SymmetricMatrix, such that only half of the matrix has to be filled with values.
        for (int kk = 0; kk <= k; kk++)
        {
            out.Ematrix(k, kk) += c_mfm * dr[k] * dr[kk] * wk;
        }
    }

    // prepare for the second order gradient calculation
    // compare Groth+2023 Eq. (35)
    for (int var = 0; var < numvar; var++)
    {
        for (int k = 0; k < NUMDIMS; k++)
        {
            out.gradW[var][k] += c_mfm * dr[k] * (SphP[j].Wprim[var] - local.Wprim[var]) * wk;
        }
    }

    // Special slope limiter terms
#if MFM_SLOPE_LIMITER == LIMITER_AREPO || MFM_SLOPE_LIMITER == LIMITER_SCALAR || MFM_SLOPE_LIMITER == LIMITER_GIZMO
#ifdef WINDS
    if ((SphP[j].DelayTime <= 0) && (local.DelayTime <= 0))
#endif // WINDS
        for (int var = 0; var < numvar; var++)
        {
            out.Wmin[var] = std::min(out.Wmin[var], SphP[j].Wprim[var]);
            out.Wmax[var] = std::max(out.Wmax[var], SphP[j].Wprim[var]);
        }
#endif // MFM_SLOPE_LIMITER == LIMITER_AREPO || MFM_SLOPE_LIMITER == LIMITER_SCALAR || MFM_SLOPE_LIMITER ==
       // LIMITER_GIZMO
#if MFM_SLOPE_LIMITER == LIMITER_SCALAR || MFM_SLOPE_LIMITER == LIMITER_GIZMO
#ifdef WINDS
    if ((SphP[j].DelayTime <= 0) && (local.DelayTime <= 0))
#endif // WINDS
    {
        out.DistNgbSqdMax = std::max(out.DistNgbSqdMax, MyFloat(kernel.r2));
    }
#endif // MFM_SLOPE_LIMITER == LIMITER_SCALAR || MFM_SLOPE_LIMITER == LIMITER_GIZMO
    // Velocity smoothed over the neighbors used in the MUSCL scheme
    for (int k = 0; k < mfm_numdims; k++)
    {
        out.Vel_smooth[k] += c_mfm * P[j].Mass * SphP[j].Wprim.GetVelocity()[k];
    }
    // the velocity is weighted by mass
    out.neighbour_mass += c_mfm * P[j].Mass;

    if (kernel.r > 0)
    {
        const double invr = 1.0 / kernel.r;
        // first order SPH like gradient
        for (int var = 0; var < numvar; var++)
        {
            for (int k = 0; k < NUMDIMS; k++)
            {
                out.gradWSph[var][k] -= c_mfm * dr[k] * (SphP[j].Wprim[var] - local.Wprim[var]) * dwk * invr;
            }
        }

        Vector<mfm_numdims> dv;
        for (int k = 0; k < mfm_numdims; k++)
        {
            dv[k] = c_mfm * (SphP[j].Wprim.GetVelocity()[k] - local.Wprim.GetVelocity()[k]);
        }
#ifdef WINDS
        if ((SphP[j].DelayTime <= 0) && (local.DelayTime <= 0))
#endif // WINDS
        {
            out.MaxVelSquareNgb = std::max(out.MaxVelSquareNgb, dv.GetMagnitudeSquared());
        }

#ifdef GT_DUST
        for (int var = 0; var < numvar; var++)
        {
            for (int k = 0; k < NUMDIMS; k++)
            {
                out.gradW_dust[var][k] += c_mfm * dr[k] * (SphP[j].Wprim_dust[var] - local.Wprim_dust[var]) * wk;
            }
        }
        for (int var = 0; var < numvar; var++)
        {
            out.Wmin_dust[var] = std::min(out.Wmin_dust[var], SphP[j].Wprim_dust[var]);
            out.Wmax_dust[var] = std::max(out.Wmax_dust[var], SphP[j].Wprim_dust[var]);
        }
#endif // GT_DUST
    } // if(kernel.r > 0)
}
