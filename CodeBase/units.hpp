/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief This file contains the declaration of the class used for comoving factors.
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

#ifndef OPENGADGET3_COSMO_HPP
#define OPENGADGET3_COSMO_HPP

#include "../CodeBase/precision.hpp"
#include <cmath>

namespace OpenGadget3
{
/**
 * @brief Basic unit class to simplify unit conversions throughout the code.
 *
 * To avoid errors because of wrong conversions, this class should be used instead of individual definitions of the
 * conversion at each place.
 */
class Units
{
  public:
    // general time variables
    double atime, a2inv, a3inv, afac1, afac2, afac3, hubble_a;
    // units
    double UnitLength_in_cm, UnitVelocity_in_cm_per_s, UnitMass_in_g, UnitTime_in_s, UnitDensity_in_cgs,
        UnitPressure_in_cgs, UnitCoolingRate_in_cgs, UnitEnergy_in_cgs, UnitLength_remove_h0, UnitVelocity_remove_h0,
        UnitMass_remove_h0, UnitTime_remove_h0, UnitDensity_remove_h0, UnitPressure_remove_h0,
        UnitCoolingRate_remove_h0, UnitEnergy_remove_h0;
#ifdef MAGNETIC
    double UnitMagneticField_in_gauss, UnitMagneticField_remove_h0;
#endif // MAGNETIC
    // comoving-physical conversion factors
    MyFloat timestep_to_physical, length_to_physical, volume_to_comoving, mass_to_physical, density_to_physical,
        pressure_to_physical, velocity_to_physical, accel_to_physical, velocity_to_comoving;
#ifdef LMB_SPECTRAL_CRs
    MyFloat cr_pressure_to_physical;
#endif // LMB_SPECTRAL_CRs
#ifdef MAGNETIC
    MyFloat bfld_to_physical, bfld_to_comoving;
#ifdef DIVBCLEANING_DEDNER
    MyFloat cleaning_phi_to_physical, cleaning_phi_to_comoving;
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC

    /**
     * @brief Constructor.
     */
    Units(){};

    /**
     * @brief initialize all conversion factors from (physical) code units to cgs.
     */
    void init_cgs_factors(double l_unit, double v_unit, double m_unit)
    {
        UnitLength_in_cm = l_unit;
        UnitVelocity_in_cm_per_s = v_unit;
        UnitMass_in_g = m_unit;
        UnitTime_in_s = UnitLength_in_cm / UnitVelocity_in_cm_per_s;
        UnitDensity_in_cgs = UnitMass_in_g / pow(UnitLength_in_cm, 3);
        UnitPressure_in_cgs = UnitMass_in_g / UnitLength_in_cm / pow(UnitTime_in_s, 2);
        UnitCoolingRate_in_cgs = UnitPressure_in_cgs / UnitTime_in_s;
        UnitEnergy_in_cgs = UnitMass_in_g * pow(UnitLength_in_cm, 2) / pow(UnitTime_in_s, 2);
#ifdef MAGNETIC
        UnitMagneticField_in_gauss = 1 / sqrt(UnitTime_in_s * UnitTime_in_s * UnitLength_in_cm / UnitMass_in_g);
#endif // MAGNETIC
    }

    /**
     * @brief initialize all conversion factors from units including hubble factors to units without it.
     */
    void init_h0_factors(double HubbleParam)
    {
        UnitLength_remove_h0 = 1 / HubbleParam;
        UnitVelocity_remove_h0 = 1;
        UnitMass_remove_h0 = 1 / HubbleParam;
        UnitTime_remove_h0 = UnitLength_remove_h0 / UnitVelocity_remove_h0;
        UnitDensity_remove_h0 = UnitMass_remove_h0 / pow(UnitLength_remove_h0, 3);
        UnitPressure_remove_h0 = UnitMass_remove_h0 / UnitLength_remove_h0 / pow(UnitTime_remove_h0, 2);
        UnitCoolingRate_remove_h0 = UnitPressure_remove_h0 / UnitTime_remove_h0;
        UnitEnergy_remove_h0 = UnitMass_remove_h0 * pow(UnitLength_remove_h0, 2) / pow(UnitTime_remove_h0, 2);
#ifdef MAGNETIC
        UnitMagneticField_remove_h0 =
            1 / sqrt(UnitTime_remove_h0 * UnitTime_remove_h0 * UnitLength_remove_h0 / UnitMass_remove_h0);
#endif // MAGNETIC
    }

    /**
     * @brief initialize the comoving factors used for conversion.
     *
     * This function should be called once per timestep to make sure the later conversion is done correctly.
     */
    virtual void init_cosmo_values(double time) = 0;
    /**
     * @brief initialize the conversion factors from comoving code units to physical code units.
     */
    virtual void set_comoving_physical_conversion_factors() = 0;
};

/**
 * @brief Unit class for the non comoving case to simplify unit conversions throughout the code.
 *
 * To avoid errors because of wrong conversions, this class should be used instead of individual definitions of the
 * conversion at each place.
 */
class UnitsNoncomoving final : public Units
{
  public:
    /**
     * @brief Constructor.
     */
    UnitsNoncomoving(){};

    /**
     * @brief initialize the comoving factors used for conversion.
     *
     * This function should be called once per timestep to make sure the later conversion is done correctly.
     * For the non comoving case, these are all set to one.
     */
    void init_cosmo_values(double time) override
    {
        atime = 1.0;
        a2inv = 1.0;
        a3inv = 1.0;
        afac1 = 1.0;
        afac2 = 1.0;
        afac3 = 1.0;
        hubble_a = 1.0;
        set_comoving_physical_conversion_factors();
    }
    /**
     * @brief initialize the conversion factors from comoving code units to physical code units.
     *
     * For the non comoving case, these are all set to one.
     */
    void set_comoving_physical_conversion_factors() override
    {
        timestep_to_physical = 1;
        length_to_physical = 1;
        volume_to_comoving = 1;
        mass_to_physical = 1;
        density_to_physical = 1;
        pressure_to_physical = 1;
        velocity_to_physical = 1;
        accel_to_physical = 1;
        velocity_to_comoving = 1;
#ifdef LMB_SPECTRAL_CRs
        cr_pressure_to_physical = 1;
#endif // LMB_SPECTRAL_CRs
#ifdef MAGNETIC
        bfld_to_physical = 1;
        bfld_to_comoving = 1;
#ifdef DIVBCLEANING_DEDNER
        cleaning_phi_to_physical = 1;
        cleaning_phi_to_comoving = 1;
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
    }
};

/**
 * @brief Unit class for the comoving case to simplify unit conversions throughout the code.
 *
 * To avoid errors because of wrong conversions, this class should be used instead of individual definitions of the
 * conversion at each place.
 */
class UnitsComoving final : public Units
{
  public:
    /**
     * @brief Constructor.
     */
    UnitsComoving(){};

    /**
     * @brief initialize the comoving factors used for conversion.
     *
     * This function should be called once per timestep to make sure the later conversion is done correctly.
     */
    void init_cosmo_values(double time) override;

    /**
     * @brief initialize the conversion factors from comoving code units to physical code units.
     */
    void set_comoving_physical_conversion_factors() override
    {
        /* Comoving timestep to physical timestep */
        timestep_to_physical = 1 / hubble_a;

        /* Comoving length to physical length */
        length_to_physical = atime;
        /* Physical volume to comoving volume */
        volume_to_comoving = a3inv;

        /* Comoving mass to physical mass (doesn't do anything) */
        mass_to_physical = 1;

        /* Comoving density to physical density */
        density_to_physical = a3inv;

        /* Comoving pressure to physical pressure */
        // ToDo: Account for different gammas!
        pressure_to_physical = a3inv / afac1;

#ifdef LMB_SPECTRAL_CRs
        /* Comoving CR pressure to physical CR pressure */
        cr_pressure_to_physical = a2inv * a2inv;
#endif // LMB_SPECTRAL_CRs

        /* Comoving velocity to physical velocity */
        velocity_to_physical = 1 / atime;

        /* Comoving (gravitation) acceleration to physical acceleration */
        accel_to_physical = a2inv;

        /* Physical velocity to comoving velocity */
        velocity_to_comoving = atime;

#ifdef MAGNETIC
        bfld_to_physical = a2inv;
        bfld_to_comoving = atime * atime;
#ifdef DIVBCLEANING_DEDNER
        cleaning_phi_to_physical = a3inv;

        cleaning_phi_to_comoving = atime * atime * atime;
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
    }
};
} // namespace OpenGadget3

#endif // OPENGADGET3_COSMO_HPP
