/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief This file contains default behaviour for switches for the code.
 *
 * This files contains options for switches, that are used to control the code.
 * In this file default values are set as well as conditional behaviour for switches,
 * which rely on each other are defined.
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

#ifndef SWITCHES_HPP
#define SWITCHES_HPP

#if defined(fSIDM) || defined(rSIDM) || defined(fIDM) || defined(rIDM)
#include "../mSIDM/switches.hpp"
#endif // defined(fSIDM) || defined(rSIDM) || defined(fIDM) || defined(rIDM)

#ifndef AR_GREEN_TREE_HSML_FRACTION
#define AR_GREEN_TREE_HSML_FRACTION 0.5
#endif // AR_GREEN_TREE_HSML_FRACTION

#ifdef AR_XMAS_TREE
#ifndef AR_XMAS_TREE_FACTOR
#define AR_XMAS_TREE_FACTOR 500
#endif // AR_XMAS_TREE_FACTOR
#endif // AR_XMAS_TREE

#ifndef DENSITY_LESS_NGB_FACTOR
#define DENSITY_LESS_NGB_FACTOR 1
#endif // DENSITY_LESS_NGB_FACTOR

#ifndef DENSITY_LESS_NGB_FACTOR_SUB
#define DENSITY_LESS_NGB_FACTOR_SUB 1
#endif // DENSITY_LESS_NGB_FACTOR_SUB

#ifndef HSML_LESS_NGB_FACTOR
#define HSML_LESS_NGB_FACTOR 1
#endif // HSML_LESS_NGB_FACTOR

#ifndef GRADIENTS_LESS_NGB_FACTOR
#define GRADIENTS_LESS_NGB_FACTOR 1
#endif // GRADIENTS_LESS_NGB_FACTOR

#ifndef KD_BUFFER_MANAGEMENT
#define KD_BUFFER_MANAGEMENT 0.3
#endif // KD_BUFFER_MANAGEMENT

#ifdef TIMER_TIMESTAMP
#ifndef TIMESTAMP_LEVEL
#define TIMESTAMP_LEVEL 1
#endif // TIMESTAMP_LEVEL
int constexpr Timestamp_Level = TIMESTAMP_LEVEL;
#endif // TIMER_TIMESTAMP

#ifndef TIMER_LEVEL
#define TIMER_LEVEL 1
#endif // TIMER_LEVEL
int constexpr Timer_Level = TIMER_LEVEL;

#ifndef TIMER_LONG_OUTPUT
#define TIMER_LONG_OUTPUT 0
#endif // TIMER_LONG_OUTPUT
int constexpr Timer_Long_Output = TIMER_LONG_OUTPUT;

#ifndef TIMER_LIST_SYMBOL
#define TIMER_LIST_SYMBOL '*'
#endif // TIMER_LIST_SYMBOL
constexpr char Timer_List_Symbol = TIMER_LIST_SYMBOL;

#ifndef TIMER_INDENT_SYMBOL
#define TIMER_INDENT_SYMBOL '-'
#endif // TIMER_INDENT_SYMBOL
constexpr char Timer_Indent_Symbol = TIMER_INDENT_SYMBOL;

#ifdef RT_FLUID_TEST
#define CONSTANT_GRAVITY_Y -0.5
#endif // RT_FLUID_TEST

#ifndef WAKEUP
#define WAKEUP 3.
#endif // WAKEUP

#ifndef EXPERT_LEVEL
#define EXPERT_LEVEL 0
#endif // EXPERT_LEVEL

#ifndef MPISENDRECV_SIZELIMIT
#define MPISENDRECV_SIZELIMIT 2047
#endif // MPISENDRECV_SIZELIMIT
long long constexpr MPISendrecv_Sizelimit = MPISENDRECV_SIZELIMIT;

#ifdef ACC_ASYNC_COPY
#define ACC_ASYNC_COPY1 async(1)
#else
#define ACC_ASYNC_COPY1
#endif

#ifdef ACC
#define ACC_RUN
#define ACC_PROTO
#define ACC_GRAVITY
#define ACC_FORCETREE
#ifndef ACC_ACTIVEPART_CPU
#define ACC_ACTIVEPART_CPU 1000
#endif // ACC_ACTIVEPART_CPU

#ifndef ACC_ACTIVEPART_II_CPU
#define ACC_ACTIVEPART_II_CPU ACC_ACTIVEPART_CPU
#endif // ACC_ACTIVEPART_II_CPU

#ifndef ACC_GPU_NGB
#define ACC_GPU_NGB 32
#endif // ACC_GPU_NGB

#ifndef ACC_GPU_NGB_CONDUCTION
#define ACC_GPU_NGB_CONDUCTION ACC_GPU_NGB
#endif // ACC_GPU_NGB_CONDUCTION

#define ACC_CONDUCTION
#endif // ACC

#ifdef ONEDIM
#define NUMDIMS 1
#elif defined(TWODIMS)
#define NUMDIMS 2
#else // ONEDIM
#define NUMDIMS 3
#endif // ONEDIM

#define HYDRO_SPH 1
#define HYDRO_PESPH 2
#define HYDRO_MFM 3

#ifdef USE_MESHLESS_FINITE_MASS
#define GADGET_HYDRO HYDRO_MFM
#ifdef MAGNETIC
constexpr int mfm_numdims = 3;
#else // MAGNETIC
constexpr int mfm_numdims = NUMDIMS;
#endif // MAGNETIC
#elif defined(USE_PRESSURE_ENTROPY_SPH)
#define GADGET_HYDRO HYDRO_PESPH
#else // USE_MESHLESS_FINITE_MASS
#define GADGET_HYDRO HYDRO_SPH
#endif // USE_MESHLESS_FINITE_MASS

#define LIMITER_GIZMO 0
#define LIMITER_TVD_SCALAR 1
#define LIMITER_SCALAR 2
#define LIMITER_AREPO 3
#define LIMITER_NULL 4
#define LIMITER_ZERO_SLOPES 5

#ifdef SLOPE_LIMITER_ZERO_SLOPES
#define MFM_SLOPE_LIMITER LIMITER_ZERO_SLOPES
#elif defined(SLOPE_LIMITER_TVD_SCALAR)
#define MFM_SLOPE_LIMITER LIMITER_TVD_SCALAR
#elif defined(SLOPE_LIMITER_SCALAR)
#define MFM_SLOPE_LIMITER LIMITER_SCALAR
#elif defined(SLOPE_LIMITER_AREPO)
#define MFM_SLOPE_LIMITER LIMITER_AREPO
#elif defined(SLOPE_LIMITER_NULL)
#define MFM_SLOPE_LIMITER LIMITER_NULL
#else // SLOPE_LIMITER_ZERO
#define MFM_SLOPE_LIMITER LIMITER_GIZMO
#endif // SLOPE_LIMITER_ZERO

#ifndef SLOPE_LIMITER_TOLERANCE
#define SLOPE_LIMITER_TOLERANCE 1
#endif // SLOPE_LIMITER_TOLERANCE

#ifndef HLLC_RIEMANN_VERSION
#define HLLC_RIEMANN_VERSION 3
#endif // HLLC_RIEMANN_VERSION

#if (!defined(ROE_AVERAGE) && !defined(PVRS_APPROXIMATION) && !defined(TRRS_APPROXIMATION))
#define ROE_AVERAGE // other choice as standard???
#endif // (!defined(ROE_AVERAGE) && !defined(PVRS_APPROXIMATION) && !defined(TRRS_APPROXIMATION))

#ifndef MUSCL
#define NOMUSCL
#endif // MUSCL

#ifdef MAGNETIC
#ifndef DIVBFORCECORRECTION_FACTOR
#define DIVBFORCECORRECTION_FACTOR 1
#endif // DIVBFORCECORRECTION_FACTOR
#endif // MAGNETIC

#define SFR_NONE 100
#define SFR_SPRINGEL 101
#define SFR_TORNATORE 102
#define SFR_MURANTE 103

#ifdef GM_MUPPI
#ifndef MV_GM_COVER_FACT_MCLS
#define MV_GM_COVER_FACT_MCLS 1
#endif // MV_GM_COVER_FACT_MCLS
#define GADGET_SFR SFR_MURANTE
#elif defined(LT_STELLAREVOLUTION)
#define GADGET_SFR SFR_TORNATORE
#elif defined(SFR)
#define GADGET_SFR SFR_SPRINGEL
#else // GM_MUPPI
#define GADGET_SFR SFR_NONE
#endif // GM_MUPPI

#define COOLING_KATZ 101
#define COOLING_SUTHERLAND 102
#define COOLING_WAL 103
#define COOLING_LUEDERS 104

#ifdef SL_COOLING_TABLES
#define GADGET_COOLING COOLING_LUEDERS
#elif defined(LT_METAL_COOLING_WAL)
#define GADGET_COOLING COOLING_WAL
#elif defined(LT_METAL_COOLING)
#define GADGET_COOLING COOLING_SUTHERLAND
#elif defined(COOLING)
#define GADGET_COOLING COOLING_KATZ
#endif // SL_COOLING_TABLES

#ifdef NEW_FILTERS
#define N_BINS_METAL 6
#define LOG_AGE_BINS 220
#else // NEW_FILTERS
#define N_BINS_METAL 7
#define LOG_AGE_BINS 219
#endif // NEW_FILTERS

int constexpr CB07_Tot_N_Filers = 90;

#ifdef STATICNFW
#ifndef NFW_M200
#define NFW_M200 100.
#endif // NFW_M200
double constexpr Nfw_M200 = NFW_M200;

#ifndef NFW_Eps
#define NFW_Eps 0.01
#endif // NFW_Eps
double constexpr Nfw_Eps = NFW_Eps;

#ifndef NFW_C
#define NFW_C 12
#endif // NFW_C
double constexpr Nfw_C = NFW_C;
#endif // STATICNFW

#ifdef STATICBRANDT
#ifndef BRANDT_OmegaBr
#define BRANDT_OmegaBr 0.5
#endif // BRANDT_OmegaBr
double constexpr Brandt_OmegaBr = BRANDT_OmegaBr;

#ifndef BRANDT_R0
#define BRANDT_R0 2.
#endif // BRANDT_R0
double constexpr Brandt_R0 = BRANDT_R0;
#endif // STATICBRANDT

#ifdef STATICISO
#ifndef ISO_R200
#define ISO_R200 160.
#endif // ISO_R200
double constexpr Iso_R200 = ISO_R200;

#ifndef ISO_M200
#define ISO_M200 95.21
#endif // ISO_M200
double constexpr Iso_M200 = ISO_M200;

#ifndef ISO_Eps
#define ISO_Eps 0.1
#endif // ISO_Eps
double constexpr Iso_Eps = ISO_Eps;
#endif // STATICISO

#ifdef STATICHQ
#ifndef HQ_M200
#define HQ_M200 95.2401
#endif // HQ_M200
double constexpr Hq_M200 = HQ_M200;

#ifndef HQ_C
#define HQ_C 9.
#endif // HQ_C
double constexpr Hq_C = HQ_C;
#endif // STATICHQ

#ifndef REVISION
#define REVISION 0
#endif // REVISION

#ifdef GM_STARDENSITY

#ifndef GM_STARDENSITY_NEIGH
#define GM_STARDENSITY_NEIGH 0.5
#endif // GM_STARDENSITY_NEIGH

#ifndef GM_STARDENSITY_THRESH
#define GM_STARDENSITY_THRESH 0.004
#endif // GM_STARDENSITY_THRESH

#endif // GM_STARDENSITY

#ifndef VERBOSE_LEVEL
#define VERBOSE_LEVEL 0
#endif // VERBOSE_LEVEL
constexpr int Verbose_Level = VERBOSE_LEVEL;

#ifdef KSPACE_NEUTRINOS_2
/*Allow for three massive neutrino species:
 * Could be made configurable at some point
 * Neutrino masses are in eV*/
#ifndef NUSPECIES
#define NUSPECIES 3
#endif // NUSPECIES
int constexpr Nuspecies = NUSPECIES;
#endif // KSPACE_NEUTRINOS_2

#ifndef GENERATIONS
#define GENERATIONS 2 /*!< Number of star particles that may be created per gas particle */
#endif // GENERATIONS

#ifndef GRAVCOSTLEVELS
#define GRAVCOSTLEVELS 6
#endif // GRAVCOSTLEVELS
int constexpr Gravcostlevels = GRAVCOSTLEVELS;

#if defined(CHEMISTRY) || defined(UM_CHEMISTRY)
#ifdef UM_CHEMISTRY
#define T_SUP_INTERPOL_LIMIT 1.e4
#endif // UM_CHEMISTRY
#endif // defined(CHEMISTRY) || defined(UM_CHEMISTRY)

/*With slightly relativistic massive neutrinos, for consistency we need to include radiation.
 * A note on normalisation (as of 08/02/2012):
 * CAMB appears to set Omega_Lambda + Omega_Matter+Omega_K = 1,
 * calculating Omega_K in the code and specifying Omega_Lambda and Omega_Matter in the paramfile.
 * This means that Omega_tot = 1+ Omega_r + Omega_g, effectively
 * making h0 (very) slightly larger than specified.
 */
#ifdef INCLUDE_RADIATION
/*Stefan-Boltzmann constant in cgs units*/
#define STEFAN_BOLTZMANN 5.670373e-5
/* Omega_g = 4 \sigma_B T_{CMB}^4 8 \pi G / (3 c^3 H^2)*/
#define OMEGAG                                                                                                         \
    (4 * STEFAN_BOLTZMANN * 8 * M_PI * GRAVITY / (3 * C * C * C * HUBBLE * HUBBLE) * pow(T_CMB0, 4) /                  \
     All.HubbleParam / All.HubbleParam)
#if (defined KSPACE_NEUTRINOS_2) || (defined NEUTRINOS)
/*Neutrinos are included elsewhere */
#define OMEGAR OMEGAG
#else // (defined KSPACE_NEUTRINOS_2) || (defined NEUTRINOS)
/*Neutrinos are included in the radiation */
/*For massless neutrinos, rho_nu/rho_g = 7/8 (T_nu/T_cmb)^4 *N_eff, but we absorbed N_eff into T_nu above */
#define OMEGANU (OMEGAG * 7 / 8. * pow(TNU / T_CMB0, 4) * 3)
/*With massless neutrinos only, add the neutrinos to the radiation */
#define OMEGAR (OMEGAG + OMEGANU)
#endif // (defined KSPACE_NEUTRINOS_2) || (defined NEUTRINOS)
#else // INCLUDE_RADIATION
/*Default is no radiation */
#define OMEGAR 0.
#endif // INCLUDE_RADIATION

/*! ASMTH gives the scale of the short-range/long-range force split in units of FFT-mesh cells */
#ifndef ASMTH
#define ASMTH 1.25
#endif // ASMTH
double constexpr Asmth = ASMTH;

/*! RCUT gives the maximum distance (in units of the scale used for the force split) out to which short-range
 * forces are evaluated in the short-range tree walk.
 */
#ifndef RCUT
#define RCUT 4.5
#endif // RCUT
float constexpr Rcut = RCUT;

#ifndef HIGH_ART_VISC_START
#define HIGH_ART_VISC_START 0.2
#endif // HIGH_ART_VISC_START
float constexpr High_Art_Visc_Start = HIGH_ART_VISC_START;

#ifndef AVERAGE_ART_VISC
#define AVERAGE_ART_VISC 0
#endif // AVERAGE_ART_VISC
float constexpr Average_Art_Visc = AVERAGE_ART_VISC;

#ifndef HIGH_MAGN_DISP_START
#define HIGH_MAGN_DISP_START 0.2
#endif // HIGH_MAGN_DISP_START
float constexpr High_Magn_Disp_Start = HIGH_MAGN_DISP_START;

#ifndef MULTIPLEDOMAINS
#define MULTIPLEDOMAINS 16
#endif // MULTIPLEDOMAINS
int constexpr Multipledomains = MULTIPLEDOMAINS;

#ifndef TOPNODEFACTOR
#define TOPNODEFACTOR (2 * Multipledomains)
#endif // TOPNODEFACTOR
int constexpr Topnodefactor = TOPNODEFACTOR;

#endif // SWITCHES_HPP
