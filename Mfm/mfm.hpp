/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief helper function for MFM simulations.
 *
 * This file contains several helper function for MFM simulations.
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
#ifndef _OPENGADGET3_MFM_HPP_
#define _OPENGADGET3_MFM_HPP_

#include "../CodeBase/allvars.hpp"

/**
 * @brief Synchronize Entropy and Internal Energy.
 *
 * Synchronize Entropy and EntropyPred with InternalEnergy and InternalEnergyPred, which are the main variables for the
 * MFM hydro-calculation.
 *
 * @param i Index of the particle.
 */
void mfm_synchronize_entropy(int i)
{
#ifndef GT_DUST
    SphP[i].Entropy = eos->GetEntropyFromU(SphP[i].Density, SphP[i].InternalEnergy, units);
    SphP[i].EntropyPred = eos->GetEntropyFromU(SphP[i].Density, SphP[i].InternalEnergyPred, units);
#else // GT_DUST
    SphP[i].Entropy = eos->GetEntropyFromU(SphP[i].Density * onem_dustfrac(SphP[i].s), SphP[i].InternalEnergy, units);
    SphP[i].EntropyPred =
        eos->GetEntropyFromU(SphP[i].Density * onem_dustfrac(SphP[i].sPred), SphP[i].InternalEnergyPred, units);
#endif // GT_DUST
}

#ifdef MAGNETIC
/**
 * @brief Synchronize magnetic field and magnetic field*volume.
 *
 * Synchronize B and BPred with BV and BVPred, which are the main variables for the MFM mhd-calculation.
 *
 * @param i Index of the particle.
 */
void mfm_synchronize_bfield(int i)
{
    for (int k = 0; k < 3; k++)
    {
        SphP[i].B[k] = SphP[i].BV[k] * SphP[i].NumDens;
        SphP[i].BPred[k] = SphP[i].BVPred[k] * SphP[i].NumDens;
    }
}
#endif // MAGNETIC
/**
 * @brief Scale dQdt for mass changes.
 *
 * Scale dQdt according to change in mass using the new mass, e.g. after star formation.
 *
 * @param i Index of the particle.
 * @param od_mass Initial mass.
 * @param new_mass Final mass.
 */
void mfm_update_mass(int i, MyFloat old_mass, MyFloat new_mass)
{
    if ((P[i].Type == type_gas) && (old_mass > 0) && (new_mass > 0))
    {
        MyAtLeastDouble factor = new_mass / old_mass;
        // components with information about HydroAccel
        for (int j = 0; j < mfm_numdims; j++)
        {
            SphP[i].dQdt.GetMomentum()[j] *= factor;
        }
        // component with information about InternalEnergy / Entropy
        SphP[i].dQdt.GetEnergy() *= factor;
        SphP[i].Density *= factor; // according to MFM density definition based on NumDens (which stays cosntant.
#ifdef MAGNETIC
        // for (int j = 0; j < 3; j++) {
        //   SphP[i].dQdt.GetConservedBfld()[j] *= factor;
        // }
#endif // MAGNETIC
    }
}

/**
 * @brief Scale dQdt for mass changes.
 *
 * Scale dQdt according to change in mass using the mass change, e.g. after star formation.
 *
 * @param i Index of the particle.
 * @param mass_change Additional mass to be added.
 */
void mfm_add_mass(int i, MyFloat mass_change)
{
    if ((P[i].Type == type_gas) && (P[i].Mass > 0) && (P[i].Mass + mass_change > 0))
    {
        MyAtLeastDouble factor = (P[i].Mass + mass_change) / P[i].Mass;
        // components with information about HydroAccel
        for (int j = 0; j < mfm_numdims; j++)
        {
            SphP[i].dQdt.GetMomentum()[j] *= factor;
        }
        // component with information about InternalEnergy / Entropy
        SphP[i].dQdt.GetEnergy() *= factor;
        SphP[i].Density *= factor; // according to MFM density definition based on NumDens (which stays cosntant.
#ifdef MAGNETIC
        // for (int j = 0; j < 3; j++) {
        //   SphP[i].dQdt.GetConservedBfld()[j] *= factor;
        // }
#endif // MAGNETIC
    }
}

#ifdef DIVBCLEANING_DEDNER
/**
 * @brief Get inverse damping time for Phi field.
 *
 * Return the inverse of the damping time for the Phi field used for Dedner cleaning.
 *
 * @param i Index of the particle.
 * @return Damping time for Dedner cleaning.
 */
MyFloat get_t_damp_phi_inv(int i)
{
    // first estimate based on the fastest signal velocity.
    MyAtLeastDouble damping_speed = SphP[i].MaxSignalVel;
    // second estimate based on the cleaning field magnetic energy
    MyAtLeastDouble sqrt_mu0_inv = sqrt(mu0_inv);
    MyAtLeastDouble fast_magnetosonic_speed =
        eos->FastMagnetosonicSpeed(SphP[i].Density, SphP[i].InternalEnergy, sqrt_mu0_inv * SphP[i].B[0],
                                   sqrt_mu0_inv * SphP[i].B[1], sqrt_mu0_inv * SphP[i].B[2]);
    MyAtLeastDouble cleaning_energy_speed = 2.0 * sqrt_mu0_inv * SphP[i].Phi / SphP[i].MaxSignalVel;
    damping_speed =
        std::max(damping_speed, std::sqrt(fast_magnetosonic_speed * fast_magnetosonic_speed + cleaning_energy_speed));
    // also compare to the global value
    damping_speed = std::max(damping_speed, (MyAtLeastDouble)0.1 * FastestWaveSpeed);
    // if (!std::isfinite(t_damp_inv)) {
    //   t_damp_inv = 1e9;
    // }
    // todo: add more advanced value, copare Hopkins & Raives (D6)
    if (!std::isfinite(damping_speed))
    {
        damping_speed = 0.0;
    }
    return All.DivBcleaningParabolicSigma * damping_speed / get_mfm_cell_size(i);
}

/**
 * @brief Get fastest wavespeed across simulation domain.
 *
 * Return the fastest wavespeed (MaxSignalVel or FastMagnetosonicSpeed) among all particles within the simulation.
 */
MyFloat get_fastest_wave_speed()
{
    // first find the fastest wavespeed on local particles.
    MyFloat fastest_wave_speed = 0.0;

    MyAtLeastDouble sqrt_mu0_inv = sqrt(mu0_inv);
    for (int i = 0; i < N_gas; ++i)
    {
        MyFloat this_fastest_wave_speed =
            std::max(SphP[i].MaxSignalVel,
                     eos->FastMagnetosonicSpeed(SphP[i].Density, SphP[i].InternalEnergy, sqrt_mu0_inv * SphP[i].B[0],
                                                sqrt_mu0_inv * SphP[i].B[1], sqrt_mu0_inv * SphP[i].B[2]));
        fastest_wave_speed = std::max(fastest_wave_speed, this_fastest_wave_speed);
    }

    // then check across other MPI ranks
    MyFloat global_fastest_wave_speed;
    MPI_Allreduce(&fastest_wave_speed, &global_fastest_wave_speed, 1, MPI_MyFloat, MPI_MAX, MYMPI_COMM_WORLD);
    return global_fastest_wave_speed;
}
#endif // DIVBCLEANING_DEDNER

/**
 * @brief Convert MFM Godunov fluxes to hydrodynamical changes.
 *
 * Calculate the hydrodynamical acceleration, entropy change etc from the MFM Godunoc fluxes.
 * This function should be called for every drift/kick, as the conversion factors are time-dependent.
 *
 * @param i Index of the particle.
 * @param tstart_step Begin of timestep.
 * @param tend_step End of timestep.
 */
void mfm_fluxes_to_code(int i, integertime tstart_step, integertime tend_step)
{
    double dt_hydrokick, dt_entr_phys, dt_entr, dt_drift;
    double dt_hydrokick_correction, dt_entr_correction, dt_drift_correction, dt_drift_div_dt_entr;
#ifdef MAGNETIC
    double dt_mag;
    double dt_mag_correction;
#endif // MAGNETIC

    if (All.ComovingIntegrationOn)
    {
        dt_hydrokick = get_hydrokick_factor(tstart_step, tend_step);
        dt_entr = (tend_step - tstart_step) * All.Timebase_interval;
        dt_entr_phys = units->timestep_to_physical * (tend_step - tstart_step) * All.Timebase_interval;
        dt_drift = get_drift_factor(tstart_step, tend_step);
#ifdef MAGNETIC
        dt_mag = get_magkick_factor(tstart_step, tend_step);
#endif // MAGNETIC

        if (dt_entr_phys == 0)
        {
            dt_hydrokick_correction = dt_entr_correction = dt_drift_correction = dt_drift_div_dt_entr
#ifdef MAGNETIC
                = dt_mag_correction
#endif // MAGNETIC
                = 0.0; // effectively set all changes to zero. This is important in the zeroth Sync-Point.
        }
        else
        {
            dt_hydrokick_correction = dt_entr_phys / dt_hydrokick;
            dt_entr_correction = dt_entr_phys / dt_entr;
            dt_drift_correction = dt_entr_phys / dt_drift;
            dt_drift_div_dt_entr = dt_drift / dt_entr;
#ifdef MAGNETIC
            dt_mag_correction = dt_entr_phys / dt_mag;
#endif // MAGNETIC
        }
    }
    else
    {
#ifdef MAGNETIC
        dt_mag =
#endif // MAGNETIC
            dt_hydrokick = dt_entr = dt_entr_phys = dt_drift = (tend_step - tstart_step) * All.Timebase_interval;

        dt_hydrokick_correction = dt_entr_correction = dt_drift_correction = dt_drift_div_dt_entr
#ifdef MAGNETIC
            = dt_mag_correction
#endif // MAGNETIC
            = 1.0;
    }
    if (dt_entr_phys == 0)
    {
        dt_hydrokick_correction = dt_entr_correction = dt_drift_correction = dt_drift_div_dt_entr
#ifdef MAGNETIC
            = dt_mag_correction
#endif // MAGNETIC
            = 1.0;
    }

    // Update HydroAccel used in code
    for (int k = 0; k < mfm_numdims; k++)
    {
        SphP[i].HydroAccel[k] =
            units->velocity_to_comoving * SphP[i].dQdt.GetMomentum()[k] / P[i].Mass * dt_hydrokick_correction;
    }

#ifdef GT_DUST

    MyAtLeastDouble invVol = SphP[i].NumDens;
    MyAtLeastDouble DtRhoGas = SphP[i].dQdt.GetDensity() * invVol;
    MyAtLeastDouble DtRhoDust = SphP[i].dQdt_dust.GetDensity() * invVol;
    MyAtLeastDouble mg = P[i].Mass * onem_dustfrac(SphP[i].sPred);

    MyAtLeastDouble HydroAccelGas[3];
    MyAtLeastDouble HydroAccelDust[3];
    MyAtLeastDouble VelGas[3];
    MyAtLeastDouble VelDust[3];
    MyAtLeastDouble vg2 = 0.;
    MyAtLeastDouble vg_dot_Dtvg = 0.;
    for (int k = 0; k < mfm_numdims; k++)
    {
        VelDust[k] = SphP[i].VelPred[k] + onem_dustfrac(SphP[i].sPred) * SphP[i].DeltaVelPred[k];
        VelGas[k] = SphP[i].VelPred[k] - dustfrac(SphP[i].sPred) * SphP[i].DeltaVelPred[k];

        HydroAccelGas[k] = (SphP[i].dQdt.GetMomentum()[k] - VelGas[k] * SphP[i].dQdt.GetDensity()) / mg;
        HydroAccelDust[k] =
            (SphP[i].dQdt_dust[k] - VelDust[k] * SphP[i].dQdt_dust.GetDensity()) / P[i].Mass / dustfrac(SphP[i].sPred);

        vg2 += pow(VelGas[k], 2);
        vg_dot_Dtvg += VelGas[k] * HydroAccelGas[k];
    }

    MyAtLeastDouble DtRho = DtRhoGas + DtRhoDust;

    MyAtLeastDouble DtDustFrac = DtRhoDust / SphP[i].Density - dustfrac(SphP[i].sPred) / SphP[i].Density * DtRho;

    SphP[i].Dts = DtDustFrac;
    for (int k = 0; k < mfm_numdims; k++)
    {
        SphP[i].HydroAccel[k] = onem_dustfrac(SphP[i].sPred) * HydroAccelGas[k] +
                                dustfrac(SphP[i].sPred) * HydroAccelDust[k] + SphP[i].DeltaVelPred[k] * DtDustFrac;
        SphP[i].DtDeltaVel[k] = HydroAccelDust[k] - HydroAccelGas[k];
    }

    SphP[i].DtInternalEnergy = SphP[i].dQdt.GetEnergy() / mg - vg_dot_Dtvg -
                               (vg2 / 2 + SphP[i].InternalEnergyPred) / mg * SphP[i].dQdt.GetDensity();

#else // GT_DUST

    MyAtLeastDouble div_vel = limited_divvel(i);
#ifdef MAGNETIC
    const MyAtLeastDouble sqrt_mu0 = sqrt(mu0);
    // Magnetic field * volume
    for (int k = 0; k < 3; k++)
    {
        SphP[i].DtBV[k] = units->volume_to_comoving * sqrt_mu0 * units->bfld_to_comoving *
                          SphP[i].dQdt.GetConservedBfld()[k] * dt_mag_correction;
    }

    // Magnetic field
    for (int k = 0; k < 3; k++)
    {
        SphP[i].DtB[k] = units->volume_to_comoving * sqrt_mu0 * units->bfld_to_comoving *
                         SphP[i].dQdt.GetConservedBfld()[k] * SphP[i].NumDens * dt_mag_correction;
    }
    // correct for using B, not BV
    for (int k = 0; k < 3; k++)
    {
        SphP[i].DtB[k] += div_vel * SphP[i].BPred[k] * dt_mag_correction;
    }
    if (All.ComovingIntegrationOn)
    {
        for (int k = 0; k < 3; k++)
        {
            SphP[i].DtB[k] -= units->hubble_a * SphP[i].BPred[k] * dt_mag_correction; // comoving factors ???
        }
    }

#ifdef DIVBCLEANING_DEDNER
    // mass is already factored out when evaluating it from the source term
    SphP[i].DtPhi = sqrt_mu0 * units->cleaning_phi_to_comoving * SphP[i].dQdt.GetConservedCleaningPhi() *
                    dt_mag_correction; // comoving factors ?!
    // check that phi is not too large
    // limiter from Hopkins&Raives2016, Appendix E
    const MyAtLeastDouble alpha_phi_tolerance = 10.0;
    MyAtLeastDouble b_abs2 = 0.0;
    for (int k = 0; k < 3; ++k)
    {
        b_abs2 += SphP[i].B[k] * SphP[i].B[k];
    }
    if (std::abs(SphP[i].Phi) > alpha_phi_tolerance * 0.5 * SphP[i].MaxSignalVel /*other velocities?!*/ * sqrt(b_abs2))
    {
        if (SphP[i].Phi > 0)
        {
            SphP[i].DtPhi = DMIN(SphP[i].DtPhi, 0.0);
        }
        else
        {
            SphP[i].DtPhi = DMAX(SphP[i].DtPhi, 0.0);
        }
    }
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC

    // Update DtEntropy / DtInternalEnergy used in code
    SphP[i].DtInternalEnergy =
        SphP[i].dQdt.GetEnergy() / P[i].Mass * dt_entr_correction; // dQdt is internal energy in physical units
    if (All.ComovingIntegrationOn)
    {
        SphP[i].DtInternalEnergy -= 3 * GAMMA_MINUS1 * SphP[i].InternalEnergyPred * units->hubble_a *
                                    dt_entr_correction; // adiabatic hubble flux correction
    }
    SphP[i].DtEntropy =
        eos->GetEntropyFromU(SphP[i].Density, SphP[i].dQdt.GetEnergy() / P[i].Mass, units) * dt_entr_correction;
    SphP[i].DtEntropy += GAMMA_MINUS1 * eos->GetEntropyFromU(SphP[i].Density, SphP[i].InternalEnergyPred, units) *
                         div_vel *
                         dt_drift_div_dt_entr; // reduce by adiabatic energy change (only rough approximation!)

    // Energy-Entropy switch from gizmo.
    MyAtLeastDouble e_thermal, e_kinetic, e_potential;
    e_potential = 0;
    for (int k = 0; k < 3; k++)
    {
        MyAtLeastDouble grav_acc = units->accel_to_physical * P[i].GravAccel[k];
#ifdef PMGRID
        grav_acc += units->accel_to_physical * P[i].GravPM[k];
#endif // PMGRID
        e_potential += grav_acc * grav_acc;
    }
    e_potential =
        P[i].Mass * sqrt(e_potential) *
        ((MyFloat)0.5 /*is KERNEL_CORE_SIZE */ * units->length_to_physical * P[i].Hsml); // = M*|a_grav|*h (physical)
    e_kinetic = 0.5 * P[i].Mass * units->velocity_to_physical * units->velocity_to_physical * SphP[i].MaxVelSquareNgb;
    MyAtLeastDouble dEnt_Gravity = 0; // only for MFV
    MyAtLeastDouble InternalEnergy = SphP[i].InternalEnergyPred;
    MyAtLeastDouble dEnt = InternalEnergy + SphP[i].DtInternalEnergy * dt_entr + dEnt_Gravity;
    e_thermal = DMAX(0.5 * InternalEnergy, dEnt) * P[i].Mass;
    // this is the actual switch. in many cases, only one is sufficient (KE or potential).
    if (All.EpotSwitchFraction * e_potential + All.EkinSwitchFraction * e_kinetic >
        e_thermal) // recommended values on the order of 1e-2, use 0 for both to ignore the switch.
    {
        SphP[i].DtInternalEnergy = (SphP[i].Pressure / SphP[i].Density) * div_vel * dt_entr_correction;
        if (All.ComovingIntegrationOn)
        {
            SphP[i].DtInternalEnergy -=
                3 * GAMMA_MINUS1 * SphP[i].InternalEnergyPred * units->hubble_a * dt_entr_correction;
        }
        SphP[i].DtEntropy = (MyFloat)0.0; // assume purely adiabatic changes
#ifdef MAGNETIC
        for (int k = 0; k < 3; k++)
        {
            SphP[i].DtBV[k] = (1. / 3.) * SphP[i].BV[k] * div_vel;
            SphP[i].DtB[k] = SphP[i].DtBV[k] * SphP[i].NumDens + div_vel * SphP[i].BPred[k];
        }
        if (All.ComovingIntegrationOn)
        {
            for (int k = 0; k < 3; k++)
            {
                SphP[i].DtB[k] -= units->hubble_a * SphP[i].BPred[k];
            }
        }
#ifdef DIVBCLEANING_DEDNER
        SphP[i].DtPhi = (1. / 3.) * SphP[i].Phi * div_vel;
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
    }

    // add Extra variables
    SphP[i].DtEntropy += SphP[i].DtEntropyExtra;
    SphP[i].DtInternalEnergy += eos->GetUFromEntropy(SphP[i].Density, SphP[i].DtEntropyExtra, units);
    for (int k = 0; k < 3; k++)
    {
        SphP[i].HydroAccel[k] += SphP[i].HydroAccelExtra[k];
#ifdef MAGNETIC
        SphP[i].DtB[k] += SphP[i].DtBExtra[k];
        SphP[i].DtBV[k] += SphP[i].DtBExtra[k] / SphP[i].NumDens;
#endif // MAGNETIC
    }

#endif // GT_DUST
}

/**
 * @brief Return the size of MFM cells.
 *
 * The MFM particle size is not the Hsml, but should be reduced by N_ngb^(1/NUMDIMS). We can express this using the
 * inverse number density, which corresponds to the effective volume.
 *
 * @param i Index of the particle.
 */
MyFloat get_mfm_cell_size(int i)
{
#if NUMDIMS == 1
    return 1.0 / (NORM_COEFF * SphP[i].NumDens);
#elif NUMDIMS == 2
    return 1.0 / std::sqrt(NORM_COEFF * SphP[i].NumDens);
#else // NUMDIMS == 3
    return 1.0 / std::cbrt(NORM_COEFF * SphP[i].NumDens);
#endif // NUMDIMS
}

#endif // _OPENGADGET3_MFM_HPP_
