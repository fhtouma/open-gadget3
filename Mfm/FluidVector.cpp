/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares member functions of the FluidVector classes.
 *
 * This file declares member functions for the W/U/QFluidVector classes.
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
#include "FluidVector.hpp"

//-------------------------------------------------------------------------------------------------
namespace OpenGadget3
{

/**
 * @brief value-based constructor (initialize all entries using the given values).
 *
 * Convert from primitive fluid vector (W) to conserved fluid vector (Q).
 */
template <int ndim, typename T>
QFluidVector<ndim, T>::QFluidVector(const WFluidVector<ndim, T> &W, /**< [in] Primtive fluid vector to convert to Q */
                                    const T vol, /**< [in] Volume of particle */
                                    const T gamma, /**< [in] Ratio of specific heats */
                                    const T a) /**< [in] Scale factor */
{
    assert(std::isnormal(vol));
    assert(std::isnormal(gamma));
    assert(std::isnormal(W[irho]));
    assert(std::isnormal(W[ipress]));
    const T mass = W[irho] * vol;
    const T gammam1 = gamma - (T)1.0;
    T vSqd = (T)0.0;
    for (int k = 0; k < ndim; k++)
    {
        vSqd += (W[k] * W[k]);
    }
    for (int k = 0; k < ndim; k++)
    {
        data[k] = W[k] * mass;
    }
    data[irho] = mass;
    data[ipress] = W[ipress] * vol / gammam1 / pow(a, 3 * gammam1) + (T)0.5 * mass * vSqd;
#ifdef MAGNETIC
    for (int k = 0; k < 3; k++)
    {
        data[ibx + k] = W[ibx + k] * vol;
    }
    data[ipress] += 0.5 * vol * (data[ibx] * data[ibx] + data[iby] * data[iby] + data[ibz] * data[ibz]);
#endif // MAGNETIC
}

/**
 * @brief value-based constructor (initialize all entries using the given values).
 *
 * Convert from primitive fluid vector (W) to conserved fluid vector (U).
 */
template <int ndim, typename T>
UFluidVector<ndim, T>::UFluidVector(const WFluidVector<ndim, T> &W, /**< [in] Primtive fluid vector to convert to U */
                                    const T gamma) /**< [in] Ratio of specific heats */
{
    assert(std::isnormal(gamma));
    const T gammam1 = gamma - (T)1.0;
    T vSqd = (T)0.0;
    for (int k = 0; k < ndim; k++)
    {
        vSqd += (W[k] * W[k]);
    }
    for (int k = 0; k < ndim; k++)
    {
        data[k] = W[irho] * W[k];
    }
    data[irho] = W[irho];
    data[ipress] = W[ipress] / gammam1 + (T)0.5 * W[irho] * vSqd;
#ifdef MAGNETIC
    for (int k = 0; k < 3; k++)
    {
        data[ipress] += (T)0.5 * W[ibx + k] * W[ibx + k];
    }
    for (int k = 0; k < 3; k++)
    {
        data[ibx + k] = W[ibx + k];
    }
#ifdef DIVBCLEANING_DEDNER
    data[iphi] = W[irho] * W[iphi];
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
}

/**
 * @brief value-based constructor (initialize all entries using the given values).
 *
 * Convert from conserved fluid vector (Q) to primitive fluid vector (W).
 */
template <int ndim, typename T>
WFluidVector<ndim, T>::WFluidVector(const QFluidVector<ndim, T> &Q, /**< [in] Conserved fluid vector to be converted */
                                    const T vol, /**< [in] Volume of particle */
                                    const T gamma, /**< [in] Ratio of specific heats */
                                    const T a) /**< [in] Scale factor */
{
    assert(std::isnormal(gamma));
    assert(std::isnormal(vol));
    assert(std::isnormal(Q[irho]));
    const T gammam1 = gamma - (T)1.0;
    const T invMass = (T)1.0 / Q[irho];
    const T invVol = (T)1.0 / vol;
    T pSqd = (T)0.0;
    for (int k = 0; k < ndim; k++)
    {
        pSqd += (Q[k] * Q[k]);
    }
    for (int k = 0; k < ndim; k++)
    {
        data[k] = Q[k] * invMass;
    }
    data[irho] = Q[irho] * invVol;
    data[ipress] = (Q[ipress] - (T)0.5 * pSqd * invMass);
    // data[ipress] = (Q[ipress] - (T) 0.5*pSqd*invMass)*invMass*pow(data[irho],gamma);
#ifdef MAGNETIC
    for (int k = 0; k < 3; k++)
    {
        data[ibx + k] = Q[ibx + k] * invVol;
    }
    T BSqd = (T)0.0;
    for (int k = 0; k < 3; k++)
    {
        BSqd += data[ibx + k] * data[ibx + k];
    }
    data[ipress] -= (T)0.5 * BSqd;
#endif // MAGNETIC
    data[ipress] = data[ipress] * gammam1 * invVol * pow(a, 3 * gammam1);
}

/**
 * @brief value-based constructor (initialize all entries using the given values).
 *
 * Convert from conserved fluid vector (U) to primitive fluid vector (W).
 */
template <int ndim, typename T>
WFluidVector<ndim, T>::WFluidVector(const UFluidVector<ndim, T> &U, /**< [in] Conserved fluid vector to be converted */
                                    const T gamma) /**< [in] Ratio of specific heats */
{
    assert(std::isnormal(U[irho]));
    const T gammam1 = gamma - (T)1.0;
    const T invRho = (T)1.0 / U[irho];
    T pSqd = (T)0.0;
    for (int k = 0; k < ndim; k++)
    {
        pSqd += (U[k] * U[k]);
    }
    for (int k = 0; k < ndim; k++)
    {
        data[k] = U[k] * invRho;
    }
    data[irho] = U[irho];
    data[ipress] = (U[ipress] - (T)0.5 * pSqd * invRho) * gammam1;
#ifdef MAGNETIC
    T BSqd = (T)0.0;
    for (int k = 0; k < 3; k++)
    {
        BSqd += data[ibx + k] * data[ibx + k];
    }
    data[ipress] -= (T)0.5 * BSqd;
    for (int k = 0; k < 3; k++)
    {
        data[ibx + k] = U[ibx + k];
    }
#endif // MAGNETIC
}

/**
 * @brief value-based constructor (initialize all entries using the given values).
 *
 * Convert (Sph)P variables to primitive fluid vector (W).
 */
template <int ndim, typename T>
WFluidVector<ndim, T>::WFluidVector(const T *Vel, /**< [in] velocity */
#ifdef MAGNETIC
                                    const T *B, /**< [in] magnetic field */
#ifdef DIVBCLEANING_DEDNER
                                    const T Phi, /**< [in] correction term for dedner divergence cleaning */
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
                                    const T Density, /**< [in] density */
                                    const T Pressure) /**< [in] pressure */
{
    assert(std::isnormal(Density));
    for (int k = 0; k < ndim; k++)
    {
        data[k] = Vel[k];
    }
    data[irho] = Density;
    data[ipress] = Pressure;
#ifdef MAGNETIC
    for (int k = 0; k < 3; k++)
    {
        data[ibx + k] = B[k];
    }
#ifdef DIVBCLEANING_DEDNER
    data[iphi] = Phi;
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
}

template class QFluidVector<mfm_numdims, MyFloat>;
template class UFluidVector<mfm_numdims, MyFloat>;
template class WFluidVector<mfm_numdims, MyFloat>;
#ifndef FLOAT_IS_DOUBLE
// avoid duplicate explicit instantiation
template class QFluidVector<mfm_numdims, MyAtLeastDouble>;
template class UFluidVector<mfm_numdims, MyAtLeastDouble>;
template class WFluidVector<mfm_numdims, MyAtLeastDouble>;
#endif // FLOAT_IS_DOUBLE

} // namespace OpenGadget3

//-------------------------------------------------------------------------------------------------
