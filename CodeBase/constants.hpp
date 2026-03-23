
/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief This header file defines physical constants used in the code. The constants are required in CGS
 * (Centimeter-Gram-Second) units.
 *
 * @author OpenGadget3-development team, led by Volker Springel and Klaus Dolag.
 *
 * @copyright
 * Copyright (c) 2024, Volker Springel, Klaus Dolag, and all contributing authors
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

#ifndef CONSTANTS_HPP
#define CONSTANTS_HPP

namespace constants
{
constexpr MyAtLeastDouble SEC_PER_MEGAYEAR = 3.15576e13;
constexpr MyAtLeastDouble SEC_PER_YEAR = SEC_PER_MEGAYEAR / 1e6; /*seconds per Julian year*/

constexpr MyAtLeastDouble OSCILLATOR_STRENGTH = 0.41615;
constexpr MyAtLeastDouble OSCILLATOR_STRENGTH_HeII = 0.41615;
constexpr MyAtLeastDouble HUBBLE = 3.2407793e-18; /* in h/sec */
constexpr MyAtLeastDouble LYMAN_ALPHA = 1215.6e-8; /* 1215.6 Angstroem */
constexpr MyAtLeastDouble LYMAN_ALPHA_HeII = 303.8e-8; /* 303.8 Angstroem */

constexpr MyAtLeastDouble DIVV_PRECISION_COND =
    0.05; /* used when comparing |v|/h with div(v) for time dependent art conduction*/
constexpr MyAtLeastDouble DIVV_PRECISION_VISC =
    0.2; /* used when comparing |v|/h with div(v) for time dependent art viscosity*/
constexpr MyAtLeastDouble BALSARA_FAC_FOR_CSND_OVER_H = 0.1; /* used when adding csnd/h for balsara switch f */

#ifndef OLD_PHYSICAL_CONSTANTS

/* ... UPDATED physical constants (in cgs units) from https://physics.nist.gov/cuu/Constants/Table/allascii.txt and
 * https://pdg.lbl.gov/2024/reviews/rpp2024-rev-astrophysical-constants.pdf*/
constexpr MyAtLeastDouble GRAVITY = 6.67430e-8;
constexpr MyAtLeastDouble GRAVITY_HEL =
    1.32712440041279419e26; /* G*Msun in cm^3 s^-2 ("heliocentric gravitational constant" */
constexpr MyAtLeastDouble SOLAR_MASS = GRAVITY_HEL / GRAVITY;
/* defining the solar mass this way means that an internal computation of
   GRAVITY*SOLAR_MASS only has a relative uncertainty of 6e-11 */
constexpr MyAtLeastDouble SOLAR_LUM = 3.828e33; /*exact; definition of "nominal solar luminosity"*/
constexpr MyAtLeastDouble RAD_CONST = 7.56573325028e-15; /*exact, but rounded*/
constexpr MyAtLeastDouble AVOGADRO = 6.02214076e23; /*exact*/
constexpr MyAtLeastDouble BOLTZMANN = 1.380649e-16; /*exact*/
constexpr MyAtLeastDouble GAS_CONST = 8.31446261815324e7; /*exact, but rounded*/
constexpr MyAtLeastDouble C_LIGHT = 2.99792458e10; /*exact*/
constexpr MyAtLeastDouble PLANCK = 6.62607015e-27; /*exact*/
constexpr MyAtLeastDouble CM_PER_MPC = 3.085677567e24; /*exact; follows from exact definition of AU, but is rounded*/
constexpr MyAtLeastDouble CM_PER_KPC = CM_PER_MPC / 1e3;
constexpr MyAtLeastDouble CM_PER_PC = CM_PER_MPC / 1e6;
constexpr MyAtLeastDouble PROTONMASS = 1.67262192369e-24;
constexpr MyAtLeastDouble ELECTRONMASS = 9.1093837015e-28;
constexpr MyAtLeastDouble THOMSON = 6.6524587321e-25;
constexpr MyAtLeastDouble ELECTRONCHARGE = 4.803204712570263e-10; /*exact*/
constexpr MyAtLeastDouble ELECTRONVOLT_IN_ERGS = 1.602176634e-12; /*exact*/
constexpr MyAtLeastDouble eV_to_K = 11604.5;
constexpr MyAtLeastDouble eV_to_Hz = 2.417989242e14;
constexpr MyAtLeastDouble tiny = 0.0;
constexpr MyAtLeastDouble ALPHA = 1.0;

#else // OLD_PHYSICAL_CONSTANTS

/* previously used physical constants */
constexpr MyAtLeastDouble gravity = 6.672e-8;
constexpr MyAtLeastDouble solar_mass = 1.989e33;
constexpr MyAtLeastDouble solar_lum = 3.826e33;
constexpr MyAtLeastDouble rad_const = 7.565e-15;
constexpr MyAtLeastDouble avogadro = 6.0222e23;
constexpr MyAtLeastDouble boltzmann = 1.38066e-16;
constexpr MyAtLeastDouble gas_const = 8.31425e7;
constexpr MyAtLeastDouble c_light = 2.9979e10;
constexpr MyAtLeastDouble planck = 6.6262e-27;
constexpr MyAtLeastDouble cm_per_mpc = 3.085678e24;
constexpr MyAtLeastDouble protonmass = 1.6726e-24;
constexpr MyAtLeastDouble electronmass = 9.10953e-28;
constexpr MyAtLeastDouble thomson = 6.65245e-25;
constexpr MyAtLeastDouble electroncharge = 4.8032e-10;
constexpr MyAtLeastDouble electronvolt_in_ergs = 1.60217733e-12;

#endif // OLD_PHYSICAL_CONSTANTS

#ifdef MAGNETIC
#ifdef MU0_UNITY
constexpr MyAtLeastDouble mu0 = 1.0;
constexpr MyAtLeastDouble mu0_inv = 1.0;
#else // MU0_UNITY
constexpr MyAtLeastDouble mu0 = 12.566370614; /* 4pi */
constexpr MyAtLeastDouble mu0_inv = 0.079577472; /* 1/4pi */
#endif // MU0_UNITY
#endif // MAGNETIC
} // namespace constants

#endif // CONSTANTS_HPP
