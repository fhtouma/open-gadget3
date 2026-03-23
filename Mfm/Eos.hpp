/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares the Eos classes.
 *
 * This file declares a parent Eos class with derived classes for adiabatic and
 * isothermal equation-of-state.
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
#include "../CodeBase/precision.hpp"
#include "../CodeBase/units.hpp"
#include "../System/assert.hpp"
#include <cmath>

#ifndef _OPENGADGET3_EOS_HPP_
#define _OPENGADGET3_EOS_HPP_

//-------------------------------------------------------------------------------------------------
namespace OpenGadget3
{

/**
 * @class
 * @author D. A. Hubber, Updated by F. Groth
 * @date 12/03/2018
 *
 * @brief Base class for defining all equations-of-state classes in hydro computations.

 * Define functions to compute derived hydrodynamical properties such as Pressure, SooundSpeed, etc.
 */
template <int ndim, typename T = MyFloat> class Eos
{
  protected:
    const T gamma; /**< Adiabatic index / Ratio of specific heats */
    const T gammam1; /**< gamma - 1 */
    const T invgammam1; /**< 1 / (gamma - 1) */

  public:
    /**
     * @ brief constructor to set all internal variables based on adiabatic index.
     */
    Eos(const T _gamma) : gamma(_gamma), gammam1(_gamma - T(1.0)), invgammam1(T(1.0) / (_gamma - T(1.0)))
    {
        assert(_gamma > T(1.0));
    };
    /**
     * @ brief Calculate the Pressure.
     */
    virtual T Pressure(const T rho, const T u) const = 0;
    /**
     * @ brief Calculate the speed of sound.
     */
    virtual T SoundSpeed(const T u) const = 0;
#ifdef MAGNETIC
    /**
     * @ brief Calculate the fast magnetosonic speed.
     */
    virtual T FastMagnetosonicSpeed(const T rho, const T u, const T Bx, const T By, const T Bz) const = 0;
#endif // MAGNETIC

    /**
     * @ brief Calculate the specific internal energy.
     */
    virtual T SpecificInternalEnergy(const T u) const = 0;
    /**
     * @ brief Calculate the temperature.
     */
    virtual T Temperature(const T u) const = 0;

    /**
     * @ brief Return the adiabatic index gamma.
     */
    inline T GetGamma() const
    {
        return gamma;
    }
    /**
     * @ brief Return gammam1 = gamma-1.
     */
    inline T GetGammaMinusOne() const
    {
        return gammam1;
    }
    /**
     * @ brief Return invgammam1 = 1 / (gamma - 1).
     */
    inline T GetInvGammaMinusOne() const
    {
        return invgammam1;
    }

    /**
     * @ brief Calculate the internal energy based on entropy and other input quantities.
     */
    inline T GetUFromEntropy(const T rho, const T entropy, const Units *units) const
    {
        return invgammam1 * entropy * pow(units->density_to_physical * rho, gammam1);
    }
    /**
     * @ brief Calculate the entropy based on internal energy and other input quantities.
     */
    inline T GetEntropyFromU(const T rho, const T u, const Units *units) const
    {
        return gammam1 * u / pow(units->density_to_physical * rho, gammam1);
    }

    /**
     * @ brief Calculate the time derivative of the (reduced) conserved fluid vector (kinetic energy already
     * substracted, only internal energy component left, in physical units) based on time derivative of entropy and
     * other input quantities.
     */
    inline T GetDtQFromDtEntropy(const T dtentropy, const T entropy, const T u, const T mass, const T divvel,
                                 const T hubble_a) const
    {
        return u * (dtentropy / entropy - gammam1 * divvel) * hubble_a * mass;
    }
    /**
     * @ brief Calculate the time derivative of internal energy based on time derivative of entropy and other input
     * quantities.
     */
    inline T GetDtUFromDtEntropy(const T dtentropy, const T entropy, const T u, const T divvel, const T hubble_a,
                                 const int comoving_integration_on) const
    {
        T DtU = u * (dtentropy / entropy - gammam1 * divvel);
        if (comoving_integration_on)
        {
            DtU -= u * 3 * gammam1 * hubble_a;
        }
        return DtU;
    }
    /**
     * @ brief Calculate the time derivative of entropy based on time derivative of internal energy and other input
     * quantities.
     */
    inline T GetDtEntropyFromDtU(const T dtu, const T entropy, const T u, const T divvel, const T hubble_a,
                                 const int comoving_integration_on) const
    {
        T DtEntropy = entropy * dtu / u + gammam1 * divvel;
        if (comoving_integration_on)
        {
            DtEntropy += entropy * 3 * gammam1 * hubble_a;
        }
        return DtEntropy;
    }
};

/**
 * @class
 * @author D. A. Hubber, Updated by F. Groth
 * @date 12/03/2018
 *
 * @brief Adiabatic equation-of-state class.
 *
 * Define functions to compute derived hydrodynamical properties such as Pressure, SooundSpeed, etc for an
 * adiabatic equation of state with adiabaticc index gamma.
 */
template <int ndim, typename T = MyFloat> class AdiabaticEos final : public Eos<ndim, T>
{
  protected:
    using Eos<ndim, T>::gamma;
    using Eos<ndim, T>::gammam1;

  public:
    /**
     * @ brief constructor to set all internal variables based on adiabatic index.
     */
    AdiabaticEos(const T _gamma) : Eos<ndim, T>(_gamma){};

    /**
     * @ brief Calculate the adiabatic Pressure.
     */
    virtual T Pressure(const T rho, const T u) const override
    {
        return gammam1 * rho * u;
    }
    /**
     * @ brief Calculate the adiabatic speed of sound.
     */
    virtual T SoundSpeed(const T u) const override
    {
        return sqrt(gamma * gammam1 * u);
    }
#ifdef MAGNETIC
    /**
     * @ brief Calculate the adiabatic fast magnetosonic speed.
     */
    virtual T FastMagnetosonicSpeed(const T rho, const T u, const T Bx, const T By, const T Bz) const override
    {
        T cs2_rho = gamma * Pressure(rho, u); // thermal pressure
        T Bx2 = Bx * Bx;
        T Bperp2 = By * By + Bz * Bz;
        T cms2_rho = Bx2 + Bperp2 + cs2_rho;
        T tmp = Bx2 + Bperp2 - cs2_rho;
        // this formulation ensures the term in the second squareroot is positive, even numerically.
        return std::sqrt(0.5 * (cms2_rho + std::sqrt(tmp * tmp + 4 * Bperp2 * cs2_rho)) / rho);
    }
#endif // MAGNETIC

    /**
     * @ brief Calculate the adiabatic specific internal energy.
     */
    virtual T SpecificInternalEnergy(const T u) const override
    {
        return u;
    }
    /**
     * @ brief Calculate the adiabatic temperature.
     */
    virtual T Temperature(const T u) const override
    {
        return gammam1 * u;
    }
};

/**
 * @class
 * @author D. A. Hubber, Updated by F. Groth
 * @date 06/06/2018
 *
 * @brief Isothermal equation-of-state class..
 *
 * Define functions to compute derived hydrodynamical properties such as Pressure, SooundSpeed, etc for an
 * isothermal equation of state.
 */
template <int ndim, typename T = MyFloat> class IsothermalEos final : public Eos<ndim, T>
{
  protected:
    using Eos<ndim, T>::gamma;
    using Eos<ndim, T>::gammam1;
    using Eos<ndim, T>::invgammam1;

    const T temp0; /**< Isothermal temperature */
    const T muBar; /**< Mean gas particle mass */
    const T invMuBar; /**< 1 / muBar */
    const T cSound; /**< Isothermal sound speed */

  public:
    /**
     * @ brief constructor to set all internal variables (adiabatic index and isothermal variables) based on adiabatic
     * index, temperature, and mean particle mass.
     */
    IsothermalEos(const T _gamma, const T _temp0, const T _muBar)
        : Eos<ndim, T>(_gamma), temp0(_temp0), muBar(_muBar), invMuBar(T(1.0) / _muBar), cSound(sqrt(_temp0 / _muBar))
    {
        assert(std::isnormal(_temp0));
        assert(std::isnormal(_muBar));
    }

    /**
     * @ brief Calculate the isothermal Pressure.
     */
    virtual T Pressure(const T rho, const T u) const override
    {
        return rho * temp0 * invMuBar;
    }
    /**
     * @ brief Calculate the isothermal speed of sound.
     */
    virtual T SoundSpeed(const T u) const override
    {
        return cSound;
    }
#ifdef MAGNETIC
    /**
     * @ brief Calculate the isothermal fast magnetosonic speed.
     */
    virtual T FastMagnetosonicSpeed(const T rho, const T u, const T Bx, const T By, const T Bz) const override
    {
        T asq = cSound * cSound * rho;
        T vaxsq = Bx * Bx;
        T ct2 = By * By + Bz * Bz;
        T qsq = vaxsq + ct2 + asq;
        T tmp = vaxsq + ct2 - asq;
        return std::sqrt(0.5 * (qsq + std::sqrt(tmp * tmp + 4 * asq * ct2)) / rho);
    }
#endif // MAGNETIC

    /**
     * @ brief Calculate the isothermal specific internal energy.
     */
    virtual T SpecificInternalEnergy(const T u) const override
    {
        return temp0 * invgammam1 * invMuBar;
    }
    /**
     * @ brief Return the isothermal temperature.
     */
    virtual T Temperature(const T u) const override
    {
        return temp0;
    }
};

} // namespace OpenGadget3

//-------------------------------------------------------------------------------------------------
#endif // _OPENGADGET3_EOS_HPP_
