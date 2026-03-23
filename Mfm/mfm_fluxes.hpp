/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief Header file contaning functions necessary for MFM flux calculation.
 *
 * This file contains the functions necessary to performs the MFM flux calculation.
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

/**
 * @brief Check if a particle is active for MFM flux calculation.
 *
 * A particle is considered active for MFM fluxes if it is type 0 and, optionally,
 * if it is not a wind particle, has a positive mass (with BLACK_HOLES), and
 * a non-zero ID (FG_REMOVE_BND).
 *
 * @param n The index of the particle to check.
 * @return True if the particle is active for MFM flux calculation, false otherwise.
 */
static inline int flux_isactive(int n)
{
    return (P[n].Type == type_gas
#ifdef WINDS
            && SphP[n].DelayTime <= 0
#endif // WINDS
#ifdef BLACK_HOLES
            && P[n].Mass > 0
#endif // BLACK_HOLES
#ifdef FG_REMOVE_BND
            && P[n].ID != 0
#endif // FG_REMOVE_BND
    );
}

#if defined(MAGNETIC) && !defined(NO_POWELL_CLEANING)
/**
 * @brief Perform final operations of Powell cleaning after flux calculation.
 *
 * This function updated the changes in conserved quantities, including magnetic field and internal energy changes,
 * based on (numerically) non-zero magnetic field divergence terms.
 *
 * @param i Index of the particle in the SPH particle array.
 * @param dt_entr_phys Physical timestep.
 */
static inline void perform_powell_cleaning(int i, double dt_entr_phys)
{
    // divergence is non-zero due to numerical effects. Stabilize scheme by substracting relevant terms.
    // compare Powell+1999
    // MyFloat divB = 0;
    // for (int k=0; k<3; k++) {
    //   divB += SphP[i].gradW[ibx+k][k];
    // }
    // divB stays in physical units
    MyFloat divB = SphP[i].divBMfm;
    for (int k = 0; k < 3; k++)
    {
        SphP[i].dQdt.GetConservedBfld()[k] -= divB * units->velocity_to_physical * SphP[i].Wprim.GetVelocity()[k];
        SphP[i].dQ.GetConservedBfld()[k] -=
            divB * units->velocity_to_physical * SphP[i].Wprim.GetVelocity()[k] * dt_entr_phys;
    }
    for (int k = 0; k < mfm_numdims; k++)
    {
        SphP[i].dQdt.GetMomentum()[k] -= divB * units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k];
        SphP[i].dQdt.GetEnergy() -= divB * units->velocity_to_physical * SphP[i].Wprim.GetVelocity()[k] *
                                    units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k];

        SphP[i].dQ.GetMomentum()[k] -= divB * units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k] * dt_entr_phys;
        SphP[i].dQ.GetEnergy() -= divB * units->velocity_to_physical * SphP[i].Wprim.GetVelocity()[k] *
                                  units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k] * dt_entr_phys;
    }
}
#endif // defined(MAGNETIC) && !defined(NO_POWELL_CLEANING)

#if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
/**
 * @brief Perform final operations of Dedner cleaning after flux calculation.
 *
 * This function updated the changes in conserved quantities, including magnetic field changes and energy changes, based
 * on (numerically) non-zero magnetic field divergence terms in order to reduce this non-zero divergence by spreading it
 * out (Hyperbolic cleaning).
 *
 * @param i Index of the particle in the SPH particle array.
 * @param dt_entr_phys Physical timestep.
 */
static inline void perform_dedner_cleaning_mfm(int i, double dt_entr_phys)
{
    // add the gradPhi source term (so far without gradPhi_dB) to the magnetic field change:
    for (int k = 0; k < 3; k++)
    {
        SphP[i].dQdt.GetConservedBfld()[k] -= All.DivBcleaningHyperbolicSigma * HydroStoreOutMfm[i].gradPhi[k];
        SphP[i].dQ.GetConservedBfld()[k] -=
            All.DivBcleaningHyperbolicSigma * HydroStoreOutMfm[i].gradPhi[k] * dt_entr_phys;

        SphP[i].dQdt.GetEnergy() -= All.DivBcleaningHyperbolicSigma * HydroStoreOutMfm[i].gradPhi[k] *
                                    units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k];
        SphP[i].dQ.GetEnergy() -= All.DivBcleaningHyperbolicSigma * HydroStoreOutMfm[i].gradPhi[k] *
                                  units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k] * dt_entr_phys;
    }

    // now, add gradPhi_dB
    // compare Hopkins&Raives2016 equation (E4-E8)
    const MyAtLeastDouble vol_div_hsml_i =
        units->length_to_physical * units->length_to_physical / (SphP[i].NumDens * P[i].Hsml);
    double half_signal_vel = 0.5 * SphP[i].MaxSignalVel; // change to physical units

    // Hopkins&Raives2016 equation (E8)
    MyAtLeastDouble zeta = 0.0;
    for (int k = 0; k < 3; ++k)
    {
        MyAtLeastDouble zeta1 = SphP[i].dQdt.GetConservedBfld()[k];
        MyAtLeastDouble zeta2 =
            0.1 * half_signal_vel * units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k] * vol_div_hsml_i;
        zeta += zeta1 * zeta1 + zeta2 * zeta2;
    }
    // Hopkins&Raives2016 equation (E7)
    MyAtLeastDouble gradPhi_dB2 = 0.0;
    for (int k = 0; k < 3; ++k)
    {
        gradPhi_dB2 += HydroStoreOutMfm[i].gradPhi_dB[k] * HydroStoreOutMfm[i].gradPhi_dB[k];
    }
    MyAtLeastDouble alpha_phi_B = 1.0;
    if (gradPhi_dB2 > 10 * zeta * zeta)
    {
        alpha_phi_B = 10 * zeta * zeta / gradPhi_dB2;
    }
    // Hopkins&Raives2016 equation (E4)
    // apply directly to the magnetic field / energy change
    for (int k = 0; k < 3; k++)
    {
        HydroStoreOutMfm[i].gradPhi_dB[k] *= alpha_phi_B;
        SphP[i].dQdt.GetConservedBfld()[k] -= All.DivBcleaningHyperbolicSigma * HydroStoreOutMfm[i].gradPhi_dB[k];
        SphP[i].dQ.GetConservedBfld()[k] -=
            All.DivBcleaningHyperbolicSigma * HydroStoreOutMfm[i].gradPhi_dB[k] * dt_entr_phys;

        SphP[i].dQdt.GetEnergy() -= All.DivBcleaningHyperbolicSigma * HydroStoreOutMfm[i].gradPhi_dB[k] *
                                    units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k];
        SphP[i].dQ.GetEnergy() -= All.DivBcleaningHyperbolicSigma * HydroStoreOutMfm[i].gradPhi_dB[k] *
                                  units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k] * dt_entr_phys;
    }

    // limit the source terms for phi cleaning function.
    // allowed maximum
    MyAtLeastDouble b2_max = 0.0;
    for (int k = 0; k < 3; k++)
    {
        b2_max += SphP[i].Wprim.GetBfld()[k] * SphP[i].Wprim.GetBfld()[k];
    }
    b2_max *= units->bfld_to_physical * units->bfld_to_physical;
    b2_max = 100.0 * std::sqrt(b2_max) * vol_div_hsml_i;
    // limit the value if necessary
    if (std::abs(SphP[i].divBMfm) > b2_max)
    {
        SphP[i].divBMfm *= b2_max / std::abs(SphP[i].divBMfm);
    }
    // now, apply the source terms to phi
    // already divide by the mass here
    SphP[i].dQdt.GetConservedCleaningPhi() =
        -half_signal_vel * half_signal_vel * All.DivBcleaningHyperbolicSigma * SphP[i].divBMfm * SphP[i].NumDens;
    SphP[i].dQ.GetConservedCleaningPhi() = -half_signal_vel * half_signal_vel * All.DivBcleaningHyperbolicSigma *
                                           SphP[i].divBMfm * SphP[i].NumDens * dt_entr_phys;

    // make sure that nothing went seriously wrong
    if (!std::isfinite(SphP[i].dQdt.GetConservedCleaningPhi()))
    {
        SphP[i].dQdt.GetConservedCleaningPhi() = 0.0;
    }
}
#endif // defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)

/**
 * @brief Convert the total energy change to the internal energy change.
 *
 * This function substracts the kinetic energy change from the total energy change, leaving only the internal energy
 * change. If magnetic fields are active, also the magnetic energy change is substracted. The substraction includes
 * second-order terms of the time derivative.
 *
 * @param i Index of the particle in the SPH particle array.
 * @param dt_entr_phys Physical timestep.
 */
static inline void convert_total_to_internal_energy_flux(int i, double dt_entr_phys)
{
#ifndef GT_DUST
    for (int k = 0; k < mfm_numdims; k++)
    {
        SphP[i].dQdt.GetEnergy() -= (units->velocity_to_physical * SphP[i].Wprim.GetVelocity()[k] +
                                     (MyFloat)0.5 * SphP[i].dQdt.GetMomentum()[k] * dt_entr_phys / P[i].Mass) *
                                    SphP[i].dQdt.GetMomentum()[k]; // from total energy flux to internal energy flux
                                                                   // (physical units) // without the
        // dQ term, it produces too high internal energies for the shock.
        SphP[i].dQ.GetEnergy() -=
            (units->velocity_to_physical * SphP[i].Wprim.GetVelocity()[k] +
             (MyFloat)0.5 * SphP[i].dQ.GetMomentum()[k] / P[i].Mass) *
            SphP[i].dQ.GetMomentum()[k]; // from total energy flux to internal energy flux (physical units) // without
                                         // the dQ term, it produces too high internal energies for the shock.
    }
#endif // GT_DUST
#ifdef MAGNETIC
    for (int k = 0; k < 3; k++)
    {
        SphP[i].dQdt.GetEnergy() -=
            (units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k] +
             (MyFloat)0.5 * SphP[i].dQdt.GetConservedBfld()[k] * SphP[i].NumDens * dt_entr_phys +
             (MyFloat)0.5 * units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k] * limited_divvel(i) * dt_entr_phys) *
            SphP[i].dQdt.GetConservedBfld()[k]; // todo: add comoving contribution?!
        SphP[i].dQ.GetEnergy() -=
            (units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k] +
             (MyFloat)0.5 * SphP[i].dQ.GetConservedBfld()[k] * SphP[i].NumDens +
             (MyFloat)0.5 * units->bfld_to_physical * SphP[i].Wprim.GetBfld()[k] * limited_divvel(i) * dt_entr_phys) *
            SphP[i].dQ.GetConservedBfld()[k]; // should be dt_mag instead
    }
#endif // MAGNETIC
}

/**
 * @brief Evaluates the face between neighboring particles.
 *
 * This function computes the face vector and area based on the distance between two particles. The face position is
 * computed second-order based on the smoothing length of the two particles.
 *
 * @param local local hydrodynamic data structure (passed as reference).
 * @param kernel structure containing smoothing lengths and derivatives (passed as reference).
 * @param j Index of the neighboring particle.
 * @param additional_variables Additional variables needed for the computation (passed as reference).
 */
static inline void calculate_face(struct hydrodata_in &local, struct kernel_hydra &kernel, int j,
                                  struct hydrodata_additional &additional_variables)
{
    // Compute psi-tilde values (for integral gradient terms)
    additional_variables.vol_j = MyFloat(1.0) / SphP[j].NumDens;
    Vector<NUMDIMS, MyAtLeastDouble> psitildai =
        SphP[j].Bgrad * kernel.dr * (-kernel.wk_j * additional_variables.vol_j);
    Vector<NUMDIMS, MyAtLeastDouble> psitildaj = local.Bgrad * kernel.dr * (kernel.wk_i * local.Volume);

    // Compute the face pseudo-area, Aij, and corresponding unit vector, Aunit

    Vector<NUMDIMS, MyAtLeastDouble> Aij = psitildaj * local.Volume - psitildai * additional_variables.vol_j;
    additional_variables.Amag = Aij.GetMagnitude();
    additional_variables.Aunit = Aij.GetUnitVector();

    // Compute position and velocity of the working face (i.e. where the Riemann problem is solved)
    // s_star_ij = 0; /*first order*/
    MyAtLeastDouble s_star_ij = 0.5 * kernel.r * (P[j].Hsml - local.Hsml) / (local.Hsml + P[j].Hsml); /*second order */
    MyAtLeastDouble s_i = s_star_ij - 0.5 * kernel.r;
    MyAtLeastDouble s_j = s_star_ij + 0.5 * kernel.r;
    const MyAtLeastDouble r_inv = 1.0 / kernel.r;
    for (int k = 0; k < NUMDIMS; k++)
    {
        // rface[k] = MyFloat(0.5)*(2.0*local.Pos[k] + kernel.dr[k]);
        // additional_variables.drFacej[k] = rface[k] - local.Pos[k] - kernel.dr[k];
        // additional_variables.drFacei[k] = rface[k] - local.Pos[k];
        additional_variables.drFacej[k] = -kernel.dr[k] * r_inv * s_j;
        additional_variables.drFacei[k] = -kernel.dr[k] * r_inv * s_i;
        MyAtLeastDouble v_i, v_j;
#ifndef GT_DUST
        v_i = local.Wprim.GetVelocity()[k];
        v_j = SphP[j].Wprim.GetVelocity()[k];
#else // GT_DUST
        v_i = onem_dustfrac(local.sPred) * local.Wprim.GetVelocity()[k] + dustfrac(local.sPred) * local.Wprim_dust[k];
        v_j = onem_dustfrac(SphP[j].sPred) * SphP[j].Wprim.GetVelocity()[k] +
              dustfrac(SphP[j].sPred) * SphP[j].Wprim_dust[k];
#endif // GT_DUST
       // additional_variables.vface[k] = MyFloat(0.5)*(v_i + v_j);
        additional_variables.vface[k] =
            (s_j * v_i - s_i * v_j) * r_inv; // allows for face to be off-center (second-order)
    }

    if ((local.ConditionNumber > 1e12) || (SphP[j].ConditionNumber > 1e12 /*gizmo value */) ||
        (Vector<mfm_numdims>::DotProduct(additional_variables.Aunit, additional_variables.drFacei) < 0.0))
    {
        MyAtLeastDouble wt_i, wt_j;
        additional_variables.Aunit = additional_variables.drFacei.GetUnitVector();
#ifdef COOLING
        if (abs(local.Volume - additional_variables.vol_j) /
                std::min((MyAtLeastDouble)local.Volume, additional_variables.vol_j) >
            1.25)
        {
            wt_i = wt_j =
                (local.Volume * P[j].Hsml + additional_variables.vol_j * local.Hsml) / (local.Hsml + P[j].Hsml);
        }
#else // COOLING
        if (abs(local.Volume - additional_variables.vol_j) /
                std::min((MyAtLeastDouble)local.Volume, additional_variables.vol_j) >
            1.5)
        {
            wt_i = wt_j =
                (MyFloat)2.0 * local.Volume * additional_variables.vol_j / (local.Volume + additional_variables.vol_j);
        }
#endif // COOLING
        else
        {
            wt_i = local.Volume;
            wt_j = additional_variables.vol_j;
        }
        additional_variables.Amag =
            -(wt_i * local.Volume * kernel.dwk_i + wt_j * additional_variables.vol_j * kernel.dwk_j) * r_inv;
    }
}

/**
 * @brief Set additional_variables for MFM.
 *
 * This function prepares for the flux calculation by setting local variables for the interaction.
 *
 * @param local local hydrodynamic data structure (passed as reference).
 * @param j Index of the neighboring particle.
 * @param additional_variables Additional variables needed for the computation (passed as reference).
 */
static inline void set_additional_variables_ij_mfm(struct hydrodata_in &local, int j,
                                                   struct hydrodata_additional &additional_variables)
{
    additional_variables.Wi = local.Wprim;
    additional_variables.Wj = SphP[j].Wprim;
}

#ifndef NOMUSCL
/**
 * @brief Perform a half-step interpolation according to the MUSCL scheme for MFM.
 *
 * This function interpolates the hydrodynamical properties by half a timestep using the estimated time derivative.
 * Based on the updated quantities, it updates the face as well.
 *
 * @param local local hydrodynamic data structure (passed as reference).
 * @param kernel structure containing smoothing lengths and derivatives (passed as reference).
 * @param j Index of the neighboring particle.
 * @param additional_variables Additional variables needed for the computation (passed as reference).
 */
static inline void do_muscl_halfstep_interpolation(struct hydrodata_in &local, struct kernel_hydra &kernel, int j,
                                                   struct hydrodata_additional &additional_variables)
{
    // compare to the Muscl implementation in Gandalf (Hubber+2018, section 2.2.5).
    // Calculate the predicted left-hand state at the half-timestep
    WFluidVector<mfm_numdims> Wdot;
    Vector<mfm_numdims> gradWi_full[numvar];
    // fill the missing dimensions
    for (int k = 0; k < numvar; k++)
    {
        for (int kk = 0; k < NUMDIMS; k++)
        {
            gradWi_full[k][kk] = additional_variables.gradWi[k][kk];
        }
        for (int kk = NUMDIMS; kk < mfm_numdims; kk++)
        {
            gradWi_full[k][kk] = 0.0;
        }
    }
    // changes are calculated from the gradients.
    Wdot = WFluidVector<mfm_numdims>::ComputePrimitiveTimeDerivative(local.SoundSpeed * local.SoundSpeed, Wi,
                                                                     gradWi_full, additional_variables.vface);
    // update the left-hand state
    Wi += MyFloat(0.5) * dt_entr * Wdot;

    // Calculate the predicted right-hand state at the half-timestep
    const MyAtLeastDouble SoundSpeed_j = eos->SoundSpeed(SphP[j].InternalEnergyPred);
    // fill the missing dimensions
    Vector<mfm_numdims> gradWj_full[numvar];
    for (int k = 0; k < numvar; k++)
    {
        for (int kk = 0; k < NUMDIMS; k++)
        {
            gradWj_full[k][kk] = additional_variables.gradWj[k][kk];
        }
        for (int kk = NUMDIMS; kk < mfm_numdims; kk++)
        {
            gradWj_full[k][kk] = 0.0;
        }
    }
    // changes are calculated from the gradients.
    Wdot = WFluidVector<mfm_numdims>::ComputePrimitiveTimeDerivative(SoundSpeed_j * SoundSpeed_j, Wj, gradWj_full,
                                                                     additional_variables.vface);
    // now, also the right-hand state can be updated.
    Wj += MyFloat(0.5) * dt_entr * Wdot;

    // add the gravitational contribution
    for (int k = 0; k < mfm_numdims; k++)
    {
        Wi.GetVelocity()[k] += MyFloat(0.5) * dt_gravkick * local.GravAccel[k];
        Wj.GetVelocity()[k] += MyFloat(0.5) * dt_gravkick * P[j].GravAccel[k];
#ifdef PMGRID
        // local.GravAccel already contains the GravPM contribution.
        Wj.GetVelocity()[k] += MyFloat(0.5) * dt_gravkick * P[j].GravPM[k];
#endif // PMGRID
    }
    // now that the two states are updated, we have to update the face velocity:
    s_star_ij = 0.5 * kernel.r * (P[j].Hsml - local.Hsml) / (local.Hsml + P[j].Hsml); // second order
    s_i = s_star_ij - 0.5 * kernel.r;
    s_j = s_star_ij + 0.5 * kernel.r;
    const MyAtLeastDouble r_inv = 1.0 / kernel.r;
    for (int k = 0; k < NUMDIMS; k++)
    {
        s_i += 0.5 * dt_entr * local.Wprim.GetVelocity()[k] * kernel.dr[k] * r_inv;
        s_j += 0.5 * dt_entr * SphP[j].Wprim.GetVelocity()[k] * kernel.dr[k] * r_inv;
    }

    for (int k = 0; k < mfm_numdims; k++)
    {
        MyAtLeastDouble v_i, v_j;
#ifndef GT_DUST
        v_i = Wi.GetVelocity()[k];
        v_j = Wj.GetVelocity()[k];
#else // GT_DUST
        v_i = onem_dustfrac(local.sPred) * local.Wprim.GetVelocity()[k] +
              dustfrac(local.sPred) * local.Wprim_dust.GetVelocity()[k];
        v_j = onem_dustfrac(SphP[j].sPred) * SphP[j].Wprim.GetVelocity()[k] +
              dustfrac(SphP[j].sPred) * SphP[j].Wprim_dust.GetVelocity()[k];
#endif // GT_DUST
       // additional_variables.vface[k] = MyFloat(0.5)*(v_i + v_j); // first order
        additional_variables.vface[k] =
            (s_j * v_i - s_i * v_j) * r_inv; // allows for face to be off-center (second-order)
    }
}
#endif // NOMUSCL

/**
 * @brief Convert all units from comoving to physical.
 *
 * Convert hydrodynamical quantities of both interacting particles as well as the face area from comoving to physical
 * units, which are required by the Riemann solver.
 *
 * @param additional_variables Additional variables needed for the computation (passed as reference).
 */
static inline void units_to_physical(struct hydrodata_additional &additional_variables)
{
    if (All.ComovingIntegrationOn)
    {
        // Convert all quantities that are used within the Riemann solver to physical units
        // velocity
        for (int k = 0; k < mfm_numdims; k++)
        {
            additional_variables.vface[k] = units->velocity_to_physical * additional_variables.vface[k];
            additional_variables.Wi.GetVelocity()[k] =
                units->velocity_to_physical * additional_variables.Wi.GetVelocity()[k];
            additional_variables.Wj.GetVelocity()[k] =
                units->velocity_to_physical * additional_variables.Wj.GetVelocity()[k];
        }
        // density
        additional_variables.Wi.GetDensity() = units->density_to_physical * additional_variables.Wi.GetDensity();
        additional_variables.Wj.GetDensity() = units->density_to_physical * additional_variables.Wj.GetDensity();
        // pressure
        additional_variables.Wi.GetPressure() = units->pressure_to_physical * additional_variables.Wi.GetPressure();
        additional_variables.Wj.GetPressure() = units->pressure_to_physical * additional_variables.Wj.GetPressure();
#ifdef MAGNETIC
        // magnetic field
        for (int k = 0; k < 3; k++)
        {
            additional_variables.Wi.GetBfld()[k] = units->bfld_to_physical * additional_variables.Wi.GetBfld()[k];
            additional_variables.Wj.GetBfld()[k] = units->bfld_to_physical * additional_variables.Wj.GetBfld()[k];
        }
#ifdef DIVBCLEANING_DEDNER
        // cleaning function
        additional_variables.Wi.GetCleaningPhi() =
            units->cleaning_phi_to_physical * additional_variables.Wi.GetCleaningPhi();
        additional_variables.Wj.GetCleaningPhi() =
            units->cleaning_phi_to_physical * additional_variables.Wj.GetCleaningPhi();
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC

        // area, so length*length
        additional_variables.Amag = units->length_to_physical * units->length_to_physical * additional_variables.Amag;
    }
}

/**
 * @brief Evaluate godunov fluxes for MFM.
 *
 * This function uses a given Riemann solver to calculate the Godunov fluxes for MFM. Fluxes are added to the dQ(dt)
 * variable both for the local particle and the neighbor. In the MAGNETIC case, also the necessary advective term is
 * applied.
 *
 * @param local local hydrodynamic data structure (passed as reference).
 * @param j Index of the neighboring particle.
 * @param additional_variables Additional variables needed for the computation (passed as reference).
 * @param dt_entr_phys Physical timestep.
 * @param out output hydrodynamic data structure containing the computed fluxes (passed as reference).
 */
static inline void evaluate_godunov_fluxes(struct hydrodata_in &local, int j,
                                           struct hydrodata_additional &additional_variables, double dt_entr_phys,
                                           struct hydrodata_out &out)
{
    // make sure the face vector contains all relevant dimensions.
    // in particular for 1/2d MHD, the original vector is only 1/2d, but the results of the Riemann solver are 3d.
    Vector<mfm_numdims, MyAtLeastDouble> Aunit_full;
    for (int k = 0; k < NUMDIMS; k++)
    {
        Aunit_full[k] = additional_variables.Aunit[k];
    }
    for (int k = NUMDIMS; k < mfm_numdims; k++)
    {
        Aunit_full[k] = 0.0;
    }
    // use the Riemann solver to compute fluxes.
#ifndef GT_DUST
    FluxVector<mfm_numdims> flux = fluxSolver->ComputeFluxes(true, Aunit_full, additional_variables.vface,
                                                             additional_variables.Wi, additional_variables.Wj);
#else // GT_DUST
    FluxVector<mfm_numdims> flux = fluxSolver->ComputeFluxes(false, Aunit_full, additional_variables.vface,
                                                             additional_variables.Wi, additional_variables.Wj);

    FluxVector<mfm_numdims> flux_dust =
        fluxSolver->ComputeFluxes(false, Aunit_full, additional_variables.vface, Wi_dust, Wj_dust);
    flux_dust[NUMDIMS + 1] = 0.;

    QFluidVector<mfm_numdims> Qflux_dust = flux_dust * additional_variables.Amag * dt_entr_phys;

    out.dQ_dust -= Qflux_dust;
    out.dQdt_dust -= flux_dust * additional_variables.Amag;
#endif // GT_DUST
    // now we can assign the fluxes to the fluid vectors
    QFluidVector<mfm_numdims> Qflux = flux * additional_variables.Amag * dt_entr_phys;

    out.dQ -= Qflux;
    out.dQdt -= flux * additional_variables.Amag;

#ifdef MAGNETIC
    // we did not rotate Wi and Wj back! Thus, the magnetic field x-component is the magnetic field component parallel
    // to the face.
    MyAtLeastDouble Bx = 0.5 * (additional_variables.Wi.GetBfld()[0] + additional_variables.Wj.GetBfld()[0]);
    // Gaburov&Nitadori2011 equation (42)
    // consistently stay in comoving units with mu0=1 for now
    out.divBMfm += Bx * additional_variables.Amag;

#ifndef FG_NODEBOOST
    // de-boost magnetic field contribution to internal energy properly (advection term)
    MyAtLeastDouble face_vel_i = 0.0, face_vel_j = 0.0;
    for (int k = 0; k < NUMDIMS; ++k)
    {
        face_vel_i += local.Wprim.GetVelocity()[k] * additional_variables.Aunit[k];
        face_vel_j += SphP[j].Wprim.GetVelocity()[k] * additional_variables.Aunit[k]; // comoving factors ?!
    }
    MyAtLeastDouble bi2 = 0.0;
    for (int k = 0; k < mfm_numdims; ++k)
    {
        bi2 += local.Wprim.GetBfld()[k] * local.Wprim.GetBfld()[k];
    }
    bi2 *= units->bfld_to_physical * units->bfld_to_physical;
    const MyAtLeastDouble face_area_dot_vel =
        Vector<mfm_numdims, MyAtLeastDouble>::DotProduct(additional_variables.vface, Aunit_full);
    out.dQdt.GetEnergy() -=
        0.5 * bi2 * additional_variables.Amag *
        (-face_area_dot_vel +
         face_vel_i); // todo: decide what to do about this term! In principle, I think it should not be
                      // there currently. But it also improves some parts of the shock structure. Maybe
                      // leave it in the next commit as it is and then either remove or keep it.
#endif // FG_NODEBOOST
#ifdef DIVBCLEANING_DEDNER
    // Gaburov&Nitadori2011 equation (42)
    const MyAtLeastDouble Phi =
        0.5 * (additional_variables.Wi.GetCleaningPhi() + additional_variables.Wj.GetCleaningPhi());
    const MyAtLeastDouble Phi_dB = flux.GetConservedCleaningPhi();
    for (int k = 0; k < 3; k++)
    {
        // compare Hopkins&Raives2016 equation (E4) for the splitup.
        out.gradPhi[k] += Phi * additional_variables.Amag * Aunit_full[k];
        out.gradPhi_dB[k] += Phi_dB * additional_variables.Amag * Aunit_full[k];
    }
#endif // DIVBCLEANING_DEDNER

#endif // MAGNETIC

#ifndef DONT_BIN_MFM_FLUXES
    // If neighbour is in longer bin, then record opposite flux here
    // only in combination with timebin criterion in the beginning!

    // If neighbour is also at the beginning of its step, then record dQdt
    if (flux_isactive(j))
    {
#ifdef _OPENMP
        omp_set_lock(&MfmNgbLockList[j]);
#endif // _OPENMP
        SphP[j].dQ += Qflux;
        SphP[j].dQdt += flux * additional_variables.Amag;
#ifdef MAGNETIC
        SphP[j].divBMfm -= Bx * additional_variables.Amag;
        MyAtLeastDouble bj2 = 0.0;
        for (int k = 0; k < 3; k++)
        {
            bj2 += SphP[j].Wprim.GetBfld()[k] * SphP[j].Wprim.GetBfld()[k];
        }
        bj2 *= units->bfld_to_physical * units->bfld_to_physical;
#ifndef FG_NODEBOOST
        SphP[j].dQdt.GetEnergy() += 0.5 * bj2 * additional_variables.Amag * (-face_area_dot_vel + face_vel_j);
#endif // FG_NODEBOOST
#ifdef DIVBCLEANING_DEDNER
        // ensure we are within allowed range
        if (j < NumPart)
        {
            for (int k = 0; k < 3; k++)
            {
                HydroStoreOutMfm[j].gradPhi[k] -= Phi * additional_variables.Amag * Aunit_full[k];
                HydroStoreOutMfm[j].gradPhi_dB[k] -= Phi_dB * additional_variables.Amag * Aunit_full[k];
            }
        }
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
#ifdef GT_DUST
        SphP[j].dQ_dust += Qflux_dust;
        SphP[j].dQdt_dust += flux_dust * additional_variables.Amag;
#endif // GT_DUST
#ifdef _OPENMP
        omp_unset_lock(&MfmNgbLockList[j]);
#endif // _OPENMP
    }
#endif // DONT_BIN_MFM_FLUXES
}
