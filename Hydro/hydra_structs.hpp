/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief Structures for hydrodynamics calculations.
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

#ifndef HYDRA_STRUCTS_HPP
#define HYDRA_STRUCTS_HPP

#ifdef AR_FIX_TIME_DEP_ART_COND
/**
 * @brief Structure to store the maximum signal velocity for the time-dependent artificial conductivity
 */
struct hydro_store_out
{
    MyAtLeastDouble MaxSignalVelOut;
};
#endif // AR_FIX_TIME_DEP_ART_COND

#if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER) && GADGET_HYDRO == HYDRO_MFM
/**
 * @brief Structure to store the gradient of the potential
 */
struct hydro_store_out_mfm
{
    // these are also build by summation (if DONT_BIN_MFM_FLUXES is not active). Thus, also choose a high precision
    // here.
    MyAtLeastDouble gradPhi[3];
    MyAtLeastDouble gradPhi_dB[3];
};
#endif // defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER) && GADGET_HYDRO==HYDRO_MFM

/**
 * @brief Structure representing input data for hydro computations.
 *
 * This struct holds information about the state and properties of a particle
 * relevant for the hydro calculation.
 */
struct hydrodata_in
{
#if GADGET_HYDRO == HYDRO_MFM
#ifndef NOMUSCL
    MyAtLeastDouble GravAccel[3];
#endif // NOMUSCL
    MyFloat SoundSpeed;
    integertime Ti_begstep;
    MyFloat Volume;
    WFluidVector<mfm_numdims> Wprim;
    MyFloat AlphaSlope[numvar];
    Vector<NUMDIMS> gradW[numvar];
    SymmetricMatrix<NUMDIMS> Bgrad;
    MyFloat ConditionNumber;
#ifdef GT_DUST
    WFluidVector<mfm_numdims> Wprim_dust;
    MyFloat AlphaSlope_dust[numvar];
    Vector<NUMDIMS> gradW_dust[numvar];
#endif // GT_DUST
#endif // GADGET_HYDRO == HYDRO_MFM
    MyLongDouble Pos[3];
    MyFloat Vel[3];
    MyFloat Hsml;
    MyFloat Mass;
    MyFloat Density;
    MyFloat Pressure;
    MyFloat F1MHD;
    short int wakeup;
    short int TimeBin;
#if defined(WINDS) || defined(GM_MUPPI)
    MyFloat DelayTime;
#endif
#ifdef ACC_HYDRA
    MyFloat VelPred[3];
    MyFloat DivVel;
    MyFloat CurlVel;
    MyFloat MaxSignalVel;
#ifdef MAGNETIC
    union {
        MyFloat BPred[3];
    } b2;
#endif // MAGNETIC

#endif // ACC_HYDRA
#if GADGET_HYDRO == HYDRO_SPH
    MyAtLeastDouble DhsmlDensityFactor;
#elif GADGET_HYDRO == HYDRO_PESPH
    MyFloat DhsmlNumDensFactor;
    MyFloat DhsmlPressureFactor;
#elif GADGET_HYDRO == HYDRO_MFM
    MyFloat DhsmlNumDensFactor;
#endif // GADGET_HYDRO
#if defined(CS_MODEL) && defined(CS_DECOUPLING)
    MyFloat DensityNow;
    MyFloat Entropy;
    int Type;
#endif // CS_MODEL && CS_DECOUPLING
#if defined(CONDUCTION_INCLUDEMAGNETIC) || defined(NAVIERSTOKES) || (GADGET_HYDRO == HYDRO_PESPH)
    MyFloat Entropy;
#endif // CONDUCTION_INCLUDEMAGNETIC || NAVIERSTOKES

#if defined(PARTICLE_DEBUG) || defined(MAGNETIC_DIFFUSION_LIMIT) || (GADGET_HYDRO == HYDRO_MFM)
    MyIDType ID; /*!< particle identifier */
#endif // if defined(PARTICLE_DEBUG) || defined(MAGNETIC_DIFFUSION_LIMIT) || (GADGET_HYDRO == HYDRO_MFM)

#ifdef JD_VTURB
    MyFloat Vbulk[3];
#endif // JD_VTURB

#ifdef SHOCKFINDER
    MyFloat Shock_N1[3];
#ifndef SHOCKFINDER_SIMPLE
    MyFloat Shock_N2[3];
    MyFloat Shock_N3[3];
#endif // SHOCKFINDER_SIMPLE
#endif // SHOCKFINDER

#ifdef TIME_DEP_ART_COND
    MyFloat Calpha;
#ifndef NOGRAVITY
#if (TIME_DEP_ART_COND > 0)
    MyFloat Climit;
#endif // (TIME_DEP_ART_COND > 0)
#endif // NOGRAVITY
#endif // TIME_DEP_ART_COND

#ifdef NAVIERSTOKES
    MyFloat stressoffdiag[3];
    MyFloat stressdiag[3];
    MyFloat shear_visc_coeff;
#ifdef OUTPUT_ENERGY_VISC
    MyFloat visc_E;
#endif // OUTPUT_ENERGY_VISC
#ifdef NAVIERSTOKES_ANISO
    MyFloat P_aniso;
#endif // NAVIERSTOKES_ANISO
#ifdef NAVIERSTOKES_BULK
    MyFloat divvel;
#endif // NAVIERSTOKES_BULK
#endif // NAVIERSTOKES

#ifdef LMB_SPECTRAL_CRs
    MyFloat CRpPressure;
    MyFloat CRePressure;
#ifdef LMB_SPECTRAL_CRs_ARTIFICIAL_CONDUCTIVITY
#ifdef LMB_CR_PROTONS
    MyFloat CRpE[LMB_CR_PROTONS];
    MyFloat CRpN[LMB_CR_PROTONS];
#endif // LMB_CR_PROTONS
#ifdef LMB_CR_ELECTRONS
    MyFloat CReE[LMB_CR_ELECTRONS];
    MyFloat CReN[LMB_CR_ELECTRONS];
#endif // LMB_CR_ELECTRONS
#endif // LMB_SPECTRAL_CRs_ARTIFICIAL_CONDUCTIVITY
#endif // LMB_SPECTRAL_CRs

#ifdef MAGNETIC
    MyFloat BPred[3];
#ifdef TIME_DEP_MAGN_DISP
    MyFloat Balpha;
#endif // TIME_DEP_MAGN_DISP
#ifdef DIVBCLEANING_TRICCO
    MyFloat PsiPred;
    MyFloat CleanVel;
#endif
#ifdef DIVBCLEANING_DEDNER
    MyFloat PhiPred;
#endif // DIVBCLEANING_DEDNER
#ifdef HIGHER_ORDER_INDUCTION
    MyFloat dVelMatrix[3][3];
#endif
#endif // MAGNETIC

    MyFloat alpha;
    MyFloat F_Balsara;

#ifdef GM_MUPPI
    int Noartcond;
#ifdef GM_MV_MUPPI_NOWU
    int MultiPhase;
#endif // GM_MV_MUPPI_NOWU
#endif // GM_MUPPI

#ifdef GT_DUST
    MyAtLeastDouble sPred;
    MyAtLeastDouble DeltaVelPred[3];
    MyAtLeastDouble InternalEnergySPHPred;
    MyAtLeastDouble dust_fraction_smooth;
    MyAtLeastDouble visc_R;
    MyAtLeastDouble GradDustFrac;
#endif // GT_DUST
};

/**
 * @brief Structure representing output data for hydro computations.
 *
 * This struct holds information about the state and properties of a particle
 * relevant for the hydro calculation.
 */
struct hydrodata_out
{
#if GADGET_HYDRO == HYDRO_MFM
    QFluidVector<mfm_numdims, MyAtLeastDouble> dQ;
    QFluidVector<mfm_numdims, MyAtLeastDouble> dQdt;
#ifdef MAGNETIC
    MyAtLeastDouble divBMfm;
#ifdef DIVBCLEANING_DEDNER
    MyAtLeastDouble gradPhi[3];
    MyAtLeastDouble gradPhi_dB[3];
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC
#ifdef GT_DUST
    QFluidVector<mfm_numdims, MyAtLeastDouble> dQ_dust;
    QFluidVector<mfm_numdims, MyAtLeastDouble> dQdt_dust;
#endif // GT_DUST
#endif // GADGET_HYDRO == HYDRO_MFM
    MyAtLeastDouble Acc[3];
    MyAtLeastDouble DtEntropy;
#ifdef AR_FIX_TIME_DEP_ART_COND
    MyFloat MaxSignalVelOut;
#else // AR_FIX_TIME_DEP_ART_COND
    MyFloat MaxSignalVel;
#endif // AR_FIX_TIME_DEP_ART_COND

#ifdef LMB_SPECTRAL_CRs_ARTIFICIAL_CONDUCTIVITY
#ifdef LMB_CR_PROTONS
    MyAtLeastDouble DtCRpE[LMB_CR_PROTONS];
    MyAtLeastDouble DtCRpN[LMB_CR_PROTONS];
#endif // LMB_CR_PROTONS
#ifdef LMB_CR_ELECTRONS
    MyAtLeastDouble DtCReE[LMB_CR_ELECTRONS];
    MyAtLeastDouble DtCReN[LMB_CR_ELECTRONS];
#endif // LMB_CR_ELECTRONS
#endif // LMB_SPECTRAL_CRs_ARTIFICIAL_CONDUCTIVITY

#ifdef LMB_SPECTRAL_CRs_SN_SEEDING
    MyAtLeastDouble CRsSNe_injected; /*! Energy distributed among NGBs to be injected as CRs */
#endif // LMB_SPECTRAL_CRs_SN_SEEDING

#ifdef DK_SPECTRAL_SN_SEEDING
#ifdef LMB_CR_PROTONS
    MyAtLeastDouble CRsSNpN[LMB_CR_PROTONS];
    MyAtLeastDouble CRsSNpE[LMB_CR_PROTONS];
#endif // LMB_CR_PROTONS
#ifdef LMB_CR_ELECTRONS
    MyAtLeastDouble CRsSNeN[LMB_CR_ELECTRONS];
    MyAtLeastDouble CRsSNeE[LMB_CR_ELECTRONS];
#endif // LMB_CR_ELECTRONS
#endif // DK_SPECTRAL_SN_SEEDING

#ifdef SHOCKFINDER
    MyAtLeastDouble Shock_Up_V1[3];
    MyAtLeastDouble Shock_Down_V1[3];
    MyAtLeastDouble Shock_Up_Signal;
    MyAtLeastDouble Shock_Up_Weight;
    MyAtLeastDouble Shock_Down_Weight;
    MyAtLeastDouble Shock_Up_Rho;
    MyAtLeastDouble Shock_Down_Rho;
    MyAtLeastDouble Shock_Up_Pressure;
    MyAtLeastDouble Shock_Down_Pressure;

#ifndef SHOCKFINDER_SIMPLE
    MyAtLeastDouble Shock_Up_V2[3];
    MyAtLeastDouble Shock_Down_V2[3];
    MyAtLeastDouble Shock_Up_V3[3];
    MyAtLeastDouble Shock_Down_V3[3];
    MyAtLeastDouble Shock_Up_Weight23[2];
    MyAtLeastDouble Shock_Down_Weight23[2];
#endif // SHOCKFINDER_SIMPLE

#ifdef MAGNETIC
    MyAtLeastDouble Shock_Mach_Alfven;
    MyAtLeastDouble Shock_Up_Alfven;
    MyAtLeastDouble Shock_Obliquity;
#ifdef LMB_NLDSA_SLOPE
    MyAtLeastDouble Shock_Down_Alfven; /*!< Downstream Alfven to gas verlocity ratio (Caprioli+20) > */
#endif // LMB_NLDSA_SLOPE
#endif // MAGNETIC

#ifdef LMB_SPECTRAL_CRs
    MyAtLeastDouble Shock_Up_CRp_Pressure;
    MyAtLeastDouble Shock_Up_CRe_Pressure;
    MyAtLeastDouble Shock_Up_Thermal_Pressure;
#ifdef LMB_CRs_CALCULATE_P_INJ
    MyAtLeastDouble Shock_Down_Temperature;
#endif // LMB_CRs_CALCULATE_P_INJ
#endif // LMB_SPECTRAL_CRs
#endif // SHOCKFINDER

#ifdef MAGNETIC
#ifdef WINDS
    MyAtLeastDouble WindB[3];
#endif // WINDS
    MyAtLeastDouble DtB[3];
    MyAtLeastDouble magacc[3];
    MyAtLeastDouble magcorr[3];
#ifdef DIVBCLEANING_TRICCO
    MyAtLeastDouble GradPsi[3];
#endif // DIVBCLEANING_TRICCO
#ifdef DIVBCLEANING_DEDNER
    MyAtLeastDouble GradPhi[3];
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC

#if defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
    MyAtLeastDouble GradEnergy[3];
#endif // if defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
#ifdef AA_OUTPUT_GRADS
    MyAtLeastDouble GradPressure[3];
#endif // AA_OUTPUT_GRADS
#ifdef GT_DUST
    MyAtLeastDouble Dts;
    MyAtLeastDouble DtDeltaVel[3];
    MyAtLeastDouble DtInternalEnergySPH;
#endif // GT_DUST
};

/**
 * @brief Structure representing additonal data for the hydro computations.
 *
 * This struct holds additional information about the state and properties of a particle
 * relevant for the hydro calculation.
 */
struct hydrodata_additional
{
    MyAtLeastDouble p_over_rho2_i;
    MyAtLeastDouble p_over_rho2_j;
#ifdef MAGNETIC
    MyAtLeastDouble magneticspeed_i;
    MyAtLeastDouble magneticspeed_j;
    MyAtLeastDouble vcsa2_i, vcsa2_j;
    MyAtLeastDouble mf_windfac;
    MyAtLeastDouble mf_Ind;
    double mf_i;
    double mf_j;
#if defined(ARTIFICIAL_MAGNETIC_DISSIPATION) || defined(MAGNETIC_DIFFUSION)
    MyAtLeastDouble mf_dissInd;
#endif // if defined(ARTIFICIAL_MAGNETIC_DISSIPATION) || defined(MAGNETIC_DIFFUSION)
#if defined(ARTIFICIAL_MAGNETIC_DISSIPATION) || defined(MAGNETIC_DIFFUSION_HEAT)
    MyAtLeastDouble mf_dissEnt;
#endif // if  defined(ARTIFICIAL_MAGNETIC_DISSIPATION) || defined(MAGNETIC_DIFFUSION_HEAT)
    MyAtLeastDouble MagneticStressTensor_i[3][3], MagneticStressTensor_j[3][3];
#ifdef MAGNETIC_DIFFUSION_LIMIT
    MyAtLeastDouble mf_dissLimit;
#endif // MAGNETIC_DIFFUSION_LIMIT
    MyAtLeastDouble bpred_j[3];
#endif // MAGNETIC
#ifdef GT_DUST
    MyAtLeastDouble DeltaVelDissipationSwitch;
    MyAtLeastDouble mean_dust_fraction;
#endif // GT_DUST
#if GADGET_HYDRO == HYDRO_MFM
    MyAtLeastDouble vol_j;
    MyAtLeastDouble Amag;
    Vector<NUMDIMS, MyAtLeastDouble> Aunit;
    Vector<mfm_numdims, MyAtLeastDouble> vface;
    Vector<NUMDIMS, MyAtLeastDouble> drFacei;
    Vector<NUMDIMS, MyAtLeastDouble> drFacej;
    WFluidVector<mfm_numdims, MyAtLeastDouble> Wi;
    WFluidVector<mfm_numdims, MyAtLeastDouble> Wj;
    Vector<NUMDIMS, MyAtLeastDouble> gradWi[numvar];
    Vector<NUMDIMS, MyAtLeastDouble> gradWj[numvar];
#endif // GADGET_HYDRO == HYDRO_MFM
};

// define useful aliases for MFM
#if GADGET_HYDRO == HYDRO_MFM
#define fluxdata_in hydrodata_in
#define fluxdata_out hydrodata_out
#endif // GADGET_HYDRO == HYDRO_MFM

#endif // HYDRA_STRUCTS_HPP
