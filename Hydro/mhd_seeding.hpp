/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief MHD seeding routines.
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

#ifndef MHD_SEEDING_HPP
#define MHD_SEEDING_HPP

#ifdef MAGNETIC

#include "../CodeBase/allvars.hpp"
#if !(defined ACC_INCLUDE_HYDRA) && defined(ACC_HYDRA) // we reinclude this same file if ACC is active
#include "../OpenACC/gpuallvars_branch.hpp"
#endif // ACC_INCLUDE_HYDRA && ACC_HYDRA

#ifdef MAGNETIC_SN_SEEDING

/**
 * @brief Computes the contribution to the magnetic field from supernova seeding.
 *
 * This function calculates the contribution to the magnetic field from supernova seeding,
 * weighted by the smoothing kernel function. The result is added to the magnetic field
 * of the local particle.
 *
 * @param local Pointer to the local particle's hydrodynamic data.
 * @param kernel Pointer to the kernel parameters used for smoothing.
 * @param j Index of the neighboring particle from which the magnetic field contribution is obtained.
 * @param additional_variables Pointer to additional hydrodynamic data required for computation.
 * @param out Pointer to the output hydrodynamic data structure where the computed magnetic field contribution will be
 * stored.
 */
static inline void calculate_magseedrate_sn(int i, double sn_eff, double dtime)
{
    // convert from comoving to physical units
    double hsml_physical = P[i].Hsml * All.cf_atime / All.HubbleParam;

    // Beck+13, Eq. 9, without last fraction
    double bubble_expansion = All.SnSeedRadius / All.SnSeedBubble;
    double hsml_expansion = All.SnSeedBubble / hsml_physical;
    double mag_seed =
        All.SnSeedField * bubble_expansion * bubble_expansion * hsml_expansion * hsml_expansion * hsml_expansion;

    // Beck+13, Eq. 12
    double mag_norm = hsml_physical * hsml_physical * hsml_physical *
                      sqrt(0.5 * All.SnSeedSoftening * All.SnSeedSoftening * All.SnSeedSoftening *
                           (1.0 + All.SnSeedSoftening * All.SnSeedSoftening * All.SnSeedSoftening));

    // vector for the dipole moment
    // -> acceleration vector in the weak-field approximation where magnetic field is
    // frozen into plasma and dominated by external forces
    MyAtLeastDouble n_acc[3];
    for (int k = 0; k < 3; k++)
    {
        n_acc[k] = P[i].GravAccel[k] + SphP[i].HydroAccel[k];
    }

#ifdef PM_GRID
    // account for contribution by PM_GRID if defined
    for (int k = 0; k < 3; k++)
    {
        n_acc[k] += P[i].GravPM[k];
    }
#endif // PM_GRID
    // absolute value of acceleration to normalize vector for dipole moment
    MyAtLeastDouble n_abs = sqrt(n_acc[0] * n_acc[0] + n_acc[1] * n_acc[1] + n_acc[2] * n_acc[2]);

    // Beck+13, Eq. 9, conversion to comoving magnetic field code units per physical (!) timestep
    double magseed = mag_norm * sn_eff * mag_seed / (dtime * All.UnitMagneticField_in_gauss) * All.cf_atime *
                     All.cf_atime; // conversion to comoving code units

    // Beck+13, Eq. 11 (more or less)
    SphP[i].MagSeedRate[0] = magseed * n_acc[0] / n_abs;
    SphP[i].MagSeedRate[1] = magseed * n_acc[1] / n_abs;
    SphP[i].MagSeedRate[2] = magseed * n_acc[2] / n_abs;
}

#endif // MAGNETIC_SN_SEEDING
#endif // MAGNETIC
#endif // MHD_SEEDING_HPP