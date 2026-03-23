/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares the FluidVector classes.
 *
 * This file declares a parent FluidVector class with its derived classes for
 * W/U/QFluidVector.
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
#ifndef _OPENGADGET3_FLUID_VECTOR_HPP_
#define _OPENGADGET3_FLUID_VECTOR_HPP_

#include <cmath>
#include <cstdlib>
#include <math.h>
#include <ostream>

#include "Vector.hpp"

#include "../CodeBase/precision.hpp"
#include "../System/assert.hpp"

namespace OpenGadget3
{

/**
 * @brief   General fluid vector class.
 * @author  S. Heigl & D. A. Hubber, update by F. Groth
 * @date    13/02/2018
 */
template <int ndim, typename T = MyFloat> class FluidVector
{

  public:
    static const int ivx = 0;
    static const int ivy = 1;
    static const int ivz = 2;
    static const int irho = ndim;
    static const int ipress = ndim + 1;
#ifdef MAGNETIC
    static const int ibx = ndim + 2;
    static const int iby = ibx + 1;
    static const int ibz = iby + 1;
#ifdef DIVBCLEANING_DEDNER
    static const int iphi = ibz + 1;
    static const int nvar = ndim + 6;
#else // DIVBCLEANING_DEDNER
    static const int nvar = ndim + 5;
#endif // DIVBCLEANING_DEDNER
#else // MAGNETIC
    static const int nvar = ndim + 2;
#endif // MAGNETIC

  protected:
    T data[nvar]; /**< Data of Fluid vector in various forms (e.g. W, Q, U) */

  public:
    /**
     * @brief default constructor (initialize all entries to zero).
     */
    FluidVector()
    {
        for (int k = 0; k < nvar; k++)
        {
            data[k] = T(0.0);
        }
    }
    /**
     * @brief value-based constructor (initialize all entries using the given values).
     */
    FluidVector(const Vector<ndim, T> vec, const T s1, const T s2
#ifdef MAGNETIC
                ,
                const Vector<3, T> vec2
#ifdef DIVBCLEANING_DEDNER
                ,
                const T s3
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
    )
    {
        for (int k = 0; k < ndim; k++)
        {
            data[k] = vec[k];
        }
        data[irho] = s1;
        data[ipress] = s2;
#ifdef MAGNETIC
        for (int k = 0; k < 3; k++)
        {
            data[ibx + k] = vec2[k];
        }
#ifdef DIVBCLEANING_DEDNER
        data[iphi] = s3;
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
    }
    /**
     * @brief copy constructor.
     */
    template <typename U> FluidVector(FluidVector<ndim, U> other)
    {
        for (int k = 0; k < nvar; ++k)
        {
            data[k] = other[k];
        }
    }

    /**
     * @brief operator to set all entries to given value.
     */
    inline FluidVector<ndim, T> operator=(const T value)
    {
        assert(std::isfinite(value));
        for (int k = 0; k < nvar; k++)
        {
            data[k] = value;
        }
        return *this;
    }

    /**
     * @brief operator to set all as for other FluidVector.
     */
    template <typename U> inline FluidVector<ndim, T> operator=(const FluidVector<ndim, U> other)
    {
        for (int k = 0; k < nvar; k++)
        {
            data[k] = other[k];
        }
        return *this;
    }

    /**
     * @brief operator to access specific entry.
     */
    inline T &operator[](const int index)
    {
        assert(index >= 0 && index < nvar);
        return data[index];
    }

    /**
     * @brief const operator to access specific entry.
     */
    inline const T &operator[](const int index) const
    {
        assert(index >= 0 && index < nvar);
        return data[index];
    }

    /**
     * @brief vector addition operator.
     */
    inline FluidVector<ndim, T> operator+(const FluidVector<ndim, T> &other)
    {
        FluidVector<ndim, T> result;
        for (int k = 0; k < nvar; k++)
        {
            result[k] = this->data[k] + other[k];
        }
        return result;
    }

    /**
     * @brief vector substraction operator.
     */
    inline FluidVector<ndim, T> operator-(const FluidVector<ndim, T> &otherFluidVector)
    {
        FluidVector<ndim, T> result;
        for (int k = 0; k < nvar; k++)
        {
            result[k] = this->data[k] - otherFluidVector[k];
        }
        return result;
    }

    /**
     * @brief scalar multiplication operator.
     */
    inline FluidVector<ndim, T> operator*(const T multFac)
    {
        assert(std::isfinite(multFac));
        FluidVector<ndim, T> result;
        for (int k = 0; k < nvar; k++)
        {
            result[k] = this->data[k] * multFac;
        }
        return result;
    }

    /**
     * @brief vector addition assignment operator.
     */
    inline void operator+=(const FluidVector<ndim, T> &other)
    {
        for (int k = 0; k < nvar; k++)
        {
            data[k] += other[k];
        }
    }

    /**
     * @brief vector substraction assignment operator.
     */
    template <typename U> inline void operator-=(const FluidVector<ndim, U> &other)
    {
        for (int k = 0; k < nvar; k++)
        {
            data[k] -= other[k];
        }
    }

    /**
     * @brief scalar multiplication assignment operator.
     */
    inline FluidVector<ndim, T> operator*=(const T multFac)
    {
        assert(std::isfinite(multFac));
        for (int k = 0; k < nvar; k++)
        {
            data[k] *= multFac;
        }
        return (*this);
    }

    /**
     * @brief output operator (add all entries to output stream).
     */
    inline friend std::ostream &operator<<(std::ostream &out, const FluidVector<ndim, T> &FluidVector)
    {
        out << "FluidVector: (" << FluidVector[0];
        for (int k = 1; k < nvar; k++)
        {
            out << ", " << FluidVector[k];
        }
        out << ")";
        return out;
    }

    /**
     * @brief static function to generate random fluid vector.
     */
    static inline FluidVector<ndim, T> GenerateRandomFluidVector()
    {
        FluidVector<ndim, T> fv;
        for (int k = 0; k < ndim; k++)
        {
            fv[k] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
        }
        fv[irho] = T(rand() % RAND_MAX) / T(RAND_MAX);
        fv[ipress] = T(rand() % RAND_MAX) / T(RAND_MAX);
#ifdef MAGNETIC
        for (int k = 0; k < 3; k++)
        {
            fv[ibx + k] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
        }
#ifdef DIVBCLEANING_DEDNER
        fv[iphi] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
        return fv;
    }

    /**
     * @brief limit pressure and density to values greater than zero.
     */
    inline void enforce_positivity()
    {
        if (data[irho] <= (MyFloat)1.0e-30 or !std::isfinite(data[irho]))
        {
            data[irho] = 1.0e-30;
        }
        if (data[ipress] <= (MyFloat)1.0e-30 or !std::isfinite(data[ipress]))
        {
            data[ipress] = 1.0e-30;
        }
    }
};

// forward declare the other fluid vector types.
template <int ndim, typename T> class QFluidVector;

template <int ndim, typename T> class UFluidVector;

/**
 * @brief   Fluid vector of primitive quantities, W = (velocity, density, pressure)
 * @author  S. Heigl & D. A. Hubber, update by F. Groth
 * @date    14/02/2018
 */
template <int ndim, typename T = MyFloat> class WFluidVector final : public FluidVector<ndim, T>
{
  protected:
    using FluidVector<ndim, T>::data;

  public:
    using FluidVector<ndim, T>::ivx;
    using FluidVector<ndim, T>::ivy;
    using FluidVector<ndim, T>::ivz;
    using FluidVector<ndim, T>::irho;
    using FluidVector<ndim, T>::ipress;
#ifdef MAGNETIC
    using FluidVector<ndim, T>::ibx;
    using FluidVector<ndim, T>::iby;
    using FluidVector<ndim, T>::ibz;
#ifdef DIVBCLEANING_DEDNER
    using FluidVector<ndim, T>::iphi;
#else // DIVBCLEANING_DEDNER
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
    using FluidVector<ndim, T>::nvar;
    /**
     * @brief default constructor (initialize all entries to zero).
     */
    WFluidVector() : FluidVector<ndim, T>(){};
    /**
     * @brief value-based constructor (initialize all entries using the given values).
     *
     * Convert (Sph)P variables to primitive fluid vector (W).
     */
    WFluidVector(const Vector<ndim, T> v,
#ifdef MAGNETIC
                 const Vector<3, T> B,
#ifdef DIVBCLEANING_DEDNER
                 const T Phi,
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
                 const T rho, const T p)
    {
        for (int k = 0; k < ndim; k++)
        {
            data[k] = v[k];
        }
        data[irho] = rho;
        data[ipress] = p;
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
    /**
     * @brief value-based constructor (initialize all entries using the given values).
     */
    WFluidVector(const T *v,
#ifdef MAGNETIC
                 const T *B,
#ifdef DIVBCLEANING_DEDNER
                 const T Phi,
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
                 const T rho, const T p);
    /**
     * @brief value-based constructor (initialize all entries using the given values).
     *
     * Convert from conserved fluid vector (Q) to primitive fluid vector (W).
     */
    WFluidVector(const QFluidVector<ndim, T> &, const T, const T, const T);
    /**
     * @brief value-based constructor (initialize all entries using the given values).
     *
     * Convert from conserved fluid vector (U) to primitive fluid vector (W).
     */
    WFluidVector(const UFluidVector<ndim, T> &, const T);
    /**
     * @brief copy constructor.
     */
    WFluidVector(const FluidVector<ndim, T> &other)
    {
        for (int k = 0; k < nvar; k++)
        {
            data[k] = other[k];
        }
    }

    using FluidVector<ndim, T>::operator=;

    /**
     * @brief Return density.
     */
    inline T GetDensity() const
    {
        return data[irho];
    }
    /**
     * @brief Return modifyable density.
     */
    inline T &GetDensity()
    {
        return data[irho];
    }
    /**
     * @brief Return pressure.
     */
    inline T GetPressure() const
    {
        return data[ipress];
    }
    /**
     * @brief Return modifyable pressure.
     */
    inline T &GetPressure()
    {
        return data[ipress];
    }
    /**
     * @brief Return specific internal energy (in physical units!).
     */
    inline T GetSpecificInternalEnergy(const T gamma) const
    {
        return data[ipress] / (gamma - T(1.0)) / data[irho];
    }
    /**
     * @brief Return specific kinetic energy.
     */
    inline T GetSpecificKineticEnergy() const
    {
        T keTot = T(0.0);
        for (int k = 0; k < ndim; k++)
        {
            keTot += data[k] * data[k];
        }
        return T(0.5) * keTot;
    }
#ifdef MAGNETIC
    /**
     * @brief Return specific magnetic energy.
     */
    inline T GetSpecificMagneticEnergy() const
    {
        T EBTot = (T)0.0;
        for (int k = 0; k < 3; k++)
        {
            EBTot += data[ibx + k] * data[ibx + k];
        }
        return (T)0.5 * EBTot / data[irho];
    }
#endif // MAGNETIC
    /**
     * @brief Return specific total energy.
     */
    inline T GetSpecificTotalEnergy(const T gamma) const
    {
        T eTot = GetSpecificKineticEnergy() + GetSpecificInternalEnergy(gamma);
#ifdef MAGNETIC
        eTot += GetSpecificMagneticEnergy();
#endif // MAGNETIC
        return eTot;
    }
    /**
     * @brief Return velocity.
     */
    inline T const *GetVelocity() const
    {
        return &data[ivx];
    }
    /**
     * @brief Return modifyable velocity.
     */
    inline T *GetVelocity()
    {
        return &data[ivx];
    }
#ifdef MAGNETIC
    /**
     * @brief Return magnetic field.
     */
    inline const T *GetBfld() const
    {
        return &data[ibx];
    }
    /**
     * @brief Return modifyable magnetic field.
     */
    inline T *GetBfld()
    {
        return &data[ibx];
    }
#ifdef DIVBCLEANING_DEDNER
    /**
     * @brief Return cleaning phi.
     */
    inline const T GetCleaningPhi() const
    {
        return data[iphi];
    }
    /**
     * @brief Return modifyable cleaning phi.
     */
    inline T &GetCleaningPhi()
    {
        return data[iphi];
    }
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
    /**
     * @brief Function to compute the time derivative of the primitive fluid vector.
     *
     * Used in the MUSCL scheme to predict primitive properties at the half timestep.
     */
    static WFluidVector<ndim, T> ComputePrimitiveTimeDerivative(
        const T cSoundSqd, /**< [in] Sound speed squared */
        const WFluidVector<ndim, T> &W, /**< [in] Primitive fluid vector */
        const Vector<ndim, T> *gradW, /**< [in] (Slope-limited) gradients */
        const Vector<ndim, T> Vel_smooth) /**< [in] smmothed velocity over neighbours */
    {
        WFluidVector<ndim, T> Wdot;
        for (int k = 0; k < nvar; ++k)
        {
            Wdot[k] = (T)0.0;
        }
        T divV = (T)0.0;
        for (int k = 0; k < ndim; ++k)
        {
            divV += gradW[ivx + k][k];
        }
        const T invrho = (T)1.0 / W[irho];

        for (int k = 0; k < ndim; ++k)
        {
            for (int kk = 0; kk < ndim; ++kk)
            {
                Wdot[ivx + kk] -= (W[ivx + k] - Vel_smooth[k]) * gradW[ivx + kk][k];
            }
            Wdot[ivx + k] -= gradW[ipress][k] * invrho;

            Wdot[irho] -= (W[ivx + k] - Vel_smooth[k]) * gradW[irho][k];

            Wdot[ipress] -= (W[ivx + k] - Vel_smooth[k]) * gradW[ipress][k];
        }
        Wdot[irho] -= W[irho] * divV;
        Wdot[ipress] -= W[irho] * cSoundSqd * divV;
#ifdef MAGNETIC
        // magnetic field has to be divergence free, but numerically non-zero divergence can occur
        T divB = (T)0.0;
        T v2 = (T)0.0;
        for (int k = 0; k < 3; ++k)
        {
            divB += gradW[ibx + k][k];
            v2 += W[ivx + k] * W[ibx + k];
        }
        for (int k = 0; k < 3; ++k)
        {
            Wdot[ivx + k] += divB * W[ibx + k];
            for (int kk = 0; kk < 3; ++kk)
            {
                Wdot[ivx + kk] += W[ibx + k] * gradW[ibx + kk][k];
                Wdot[ibx + kk] -= (W[ivx + k] - Vel_smooth[k]) * gradW[ibx + kk][k];
                Wdot[ibx + kk] += W[ibx + k] * gradW[ivx + kk][k];
            }
            Wdot[ipress] += W[ibx + k] * (W[ivx] * gradW[ibx][k] + gradW[ivx][k] * W[ibx] + W[ivy] * gradW[iby][k] +
                                          gradW[ivy][k] * W[iby] + W[ivz] * gradW[ibz][k] + gradW[ivz][k] * W[ibz]);
            Wdot[ibx + k] += -divV * W[ibx + k] + divB * W[ivx + k];
        }
        Wdot[ipress] += divB * v2;
#endif // MAGNETIC
        return Wdot;
    }

    static inline WFluidVector<ndim, T> GenerateRandomWFluidVector()
    {
        WFluidVector<ndim, T> W;
        for (int k = 0; k < ndim; k++)
        {
            W[k] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
        }
        W[irho] = T(rand() % RAND_MAX) / T(RAND_MAX);
        W[ipress] = T(rand() % RAND_MAX) / T(RAND_MAX);
#ifdef MAGNETIC
        for (int k = 0; k < 3; k++)
        {
            W[ibx + k] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
        }
#ifdef DIVBCLEANING_DEDNER
        W[iphi] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
        return W;
    }
};

/**
 * @brief   Fluid vector of conserved quantities per volume, U = (momentum density, density, energy density)
 * @author  S. Heigl & D. A. Hubber, update by F. Groth
 * @date    14/02/2018
 */
template <int ndim, typename T = MyFloat> class UFluidVector final : public FluidVector<ndim, T>
{
  protected:
    using FluidVector<ndim, T>::data;

  public:
    using FluidVector<ndim, T>::ivx;
    using FluidVector<ndim, T>::ivy;
    using FluidVector<ndim, T>::ivz;
    using FluidVector<ndim, T>::irho;
    using FluidVector<ndim, T>::ipress;
#ifdef MAGNETIC
    using FluidVector<ndim, T>::ibx;
    using FluidVector<ndim, T>::iby;
    using FluidVector<ndim, T>::ibz;
#ifdef DIVBCLEANING_DEDNER
    using FluidVector<ndim, T>::iphi;
#else // DIVBCLEANING_DEDNER
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
    using FluidVector<ndim, T>::nvar;
    /**
     * @brief default constructor (initialize all entries to zero).
     */
    UFluidVector(const FluidVector<ndim, T> &other)
    {
        for (int k = 0; k < nvar; k++)
        {
            data[k] = other[k];
        }
    }
    /**
     * @brief value-based constructor (initialize all entries using the given values).
     *
     * Convert from conserved fluid vector (Q) to conserved fluid vector (U).
     */
    UFluidVector(const QFluidVector<ndim, T> &Q, const T vol)
    {
        assert(std::isnormal(vol));
        const T invVol = T(1.0) / vol;
        for (int k = 0; k < nvar; k++)
        {
            data[k] = Q[k] * invVol;
        }
    }
    /**
     * @brief value-based constructor (initialize all entries using the given values).
     *
     * Convert from primitive fluid vector (W) to conserved fluid vector (U).
     */
    UFluidVector(const WFluidVector<ndim, T> &, const T);
    /**
     * @brief copy constructor.
     */
    UFluidVector() : FluidVector<ndim, T>(){};

    using FluidVector<ndim, T>::operator=;

    /**
     * @brief Return density.
     */
    inline T GetDensity() const
    {
        return data[irho];
    }
    /**
     * @brief Return modifyable density.
     */
    inline T &GetDensity()
    {
        return data[irho];
    }
    /**
     * @brief Return energy density.
     */
    inline T GetEnergyDensity() const
    {
        return data[ipress];
    }
    /**
     * @brief Return modifyable energy density.
     */
    inline T &GetEnergyDensity()
    {
        return data[ipress];
    }
    /**
     * @brief Return specific internal energy (in physical units!).
     */
    T GetSpecificInternalEnergy() const;

    /**
     * @brief Return momentum density.
     */
    inline const T *GetMomentumDensity() const
    {
        return &data[ivx];
    }
    /**
     * @brief Return modifyable momentum density.
     */
    inline T *GetMomentumDensity()
    {
        return &data[ivx];
    }
    /**
     * @brief Return velocity.
     */
    inline Vector<ndim, T> GetVelocity() const
    {
        const T invRho = T(1.0) / data[irho];
        Vector<ndim, T> v;
        for (int k = 0; k < ndim; k++)
        {
            v[k] = data[k] * invRho;
        }
        return v;
    }
#ifdef MAGNETIC
    /**
     * @brief Return magnetic field.
     */
    inline const T *GetBfld() const
    {
        return &data[ibx];
    }
    /**
     * @brief Return modifyable magnetic field.
     */
    inline T *GetBfld()
    {
        return &data[ibx];
    }
#ifdef DIVBCLEANING_DEDNER
    /**
     * @brief Return cleaning phi.
     */
    inline const T GetCleaningPhi() const
    {
        return data[iphi];
    }
    /**
     * @brief Return modifyable cleaning phi.
     */
    inline T &GetCleaningPhi()
    {
        return data[iphi];
    }
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC

    /**
     * @brief static function to generate random fluid vector.
     */
    static inline UFluidVector<ndim, T> GenerateRandomUFluidVector()
    {
        UFluidVector<ndim, T> U;
        for (int k = 0; k < ndim; k++)
        {
            U[k] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
        }
        U[irho] = T(rand() % RAND_MAX) / T(RAND_MAX);
        U[ipress] = T(rand() % RAND_MAX) / T(RAND_MAX);
#ifdef MAGNETIC
        for (int k = 0; k < 3; k++)
        {
            U[ibx + k] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
        }
#ifdef DIVBCLEANING_DEDNER
        U[iphi] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
        return U;
    }
};

/**
 * @brief   Fluid vector of conserved quantities, Q = (momentum, mass, total energy)
 * @author  S. Heigl & D. A. Hubber, update by F. Groth
 * @date    14/02/2018
 */
template <int ndim, typename T = MyFloat> class QFluidVector final : public FluidVector<ndim, T>
{
  protected:
    using FluidVector<ndim, T>::data;

  public:
    static const int ivx = 0;
    static const int ivy = 1;
    static const int ivz = 2;
    static const int irho = ndim;
    static const int ipress = ndim + 1;
#ifdef MAGNETIC
    static const int ibx = ndim + 2;
    static const int iby = ibx + 1;
    static const int ibz = iby + 1;
#ifdef DIVBCLEANING_DEDNER
    static const int iphi = ibz + 1;
    static const int nvar = ndim + 6;
#else // DIVBCLEANING_DEDNER
    static const int nvar = ndim + 5;
#endif // DIVBCLEANING_DEDNER
#else // MAGNETIC
    static const int nvar = ndim + 2;
#endif // MAGNETIC

    /**
     * @brief default constructor (initialize all entries to zero).
     */
    QFluidVector() : FluidVector<ndim, T>(){};
    /**
     * @brief value-based constructor (initialize all entries using the given values).
     */
    QFluidVector(const Vector<ndim, T> p, const T m, const T E)
    {
        for (int k = 0; k < ndim; k++)
        {
            data[k] = p[k];
        }
        data[irho] = m;
        data[ipress] = E;
    }
    /**
     * @brief value-based constructor (initialize all entries using the given values).
     *
     * Convert from conserved fluid vector (U) to conserved fluid vector (Q).
     */
    QFluidVector(const UFluidVector<ndim, T> &U, const T vol)
    {
        assert(std::isnormal(vol));
        for (int k = 0; k < nvar; k++)
        {
            data[k] = U[k] * vol;
        }
    }
    /**
     * @brief value-based constructor (initialize all entries using the given values).
     *
     * Convert from primitive fluid vector (W) to conserved fluid vector (Q).
     */
    QFluidVector(const WFluidVector<ndim, T> &, const T, const T, const T);
    /**
     * @brief copy constructor.
     */
    QFluidVector(const FluidVector<ndim, T> &other)
    {
        for (int k = 0; k < nvar; k++)
        {
            data[k] = other[k];
        }
    }

    using FluidVector<ndim, T>::operator=;

    /**
     * @brief Return mass.
     */
    inline T GetMass() const
    {
        return data[irho];
    }
    /**
     * @brief Return modifyable mass.
     */
    inline T &GetMass()
    {
        return data[irho];
    }
    /**
     * @brief Return specific internal energy.
     */
    T GetSpecificInternalEnergy() const
    {
        assert(std::isnormal(data[irho]));
        const T invm = (T)1.0 / data[irho];
        // so far, this is the total energy
        T u = data[ipress] * invm;
        // kinetic energy
        T keTot = (T)0.0;
        for (int k = 0; k < ndim; ++k)
        {
            keTot += data[k] * data[k];
        }
        keTot *= T(0.5) * invm * invm;
        // substract kinetic contribution
        u -= keTot;
#ifdef MAGNETIC
        // magnetic energy
        T meTot = (T)0.0;
        for (int k = 3; k < ndim; ++k)
        {
            meTot += data[ibx + k] * data[ibx + k];
        }
        meTot *= 0.5 * invm;
        // substract magentic contribution
        u -= meTot;
#endif // MAGNETIC
        return u;
    }

    /**
     * @brief Return energy.
     */
    inline T GetEnergy() const
    {
        return data[ipress];
    }
    /**
     * @brief Return modifyable energy.
     */
    inline T &GetEnergy()
    {
        return data[ipress];
    }
    /**
     * @brief Return momentum.
     */
    inline const T *GetMomentum() const
    {
        return &data[ivx];
    }
    /**
     * @brief Return modifyable momentum.
     */
    inline T *GetMomentum()
    {
        return &data[ivx];
    }
    /**
     * @brief Return velocity.
     */
    inline Vector<ndim, T> GetVelocity() const
    {
        assert(data[irho] > T(0.0));
        const T invm = T(1.0) / data[irho];
        Vector<ndim, T> v;
        for (int k = 0; k < ndim; k++)
        {
            v[k] = data[k] * invm;
        }
        return v;
    }
#ifdef MAGNETIC
    /**
     * @brief Return magnetic field.
     */
    inline const T *GetConservedBfld() const
    {
        return &data[ibx];
    }
    /**
     * @brief Return modifyable magnetic field.
     */
    inline T *GetConservedBfld()
    {
        return &data[ibx];
    }
#ifdef DIVBCLEANING_DEDNER
    /**
     * @brief Return conserved cleaning phi.
     */
    inline const T GetConservedCleaningPhi() const
    {
        return data[iphi];
    }
    /**
     * @brief Return modifyable conserved cleaning phi.
     */
    inline T &GetConservedCleaningPhi()
    {
        return data[iphi];
    }
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC

    /**
     * @brief static function to generate random fluid vector.
     */
    static inline QFluidVector<ndim, T> GenerateRandomQFluidVector()
    {
        QFluidVector<ndim, T> Q;
        for (int k = 0; k < ndim; k++)
        {
            Q[k] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
        }
        Q[irho] = T(rand() % RAND_MAX) / T(RAND_MAX);
        Q[ipress] = T(rand() % RAND_MAX) / T(RAND_MAX);
#ifdef MAGNETIC
        for (int k = 0; k < 3; k++)
        {
            Q[ibx + k] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
        }
#ifdef DIVBCLEANING_DEDNER
        Q[iphi] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
        return Q;
    }
};

// We want to access the flux vector with the names of conserved quantities. Thus, we define it as QFluidVector, even
// though in theory it is not of that type!
template <int ndim, typename T = MyFloat> using FluxVector = QFluidVector<ndim, T>;

} // namespace OpenGadget3

//-------------------------------------------------------------------------------------------------
#endif // _OPENGADGET3_FLUID_VECTOR_HPP_
