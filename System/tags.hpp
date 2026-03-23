/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @author GADGET-development team, led by Volker Springel and Klaus Dolag.
 *
 * @section LICENSE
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
 */

#ifndef TAGS_HPP
#define TAGS_HPP

#define TAG_N 10 /*!< Various tags used for labelling MPI messages */
#define TAG_HEADER 11
#define TAG_PDATA 12
#define TAG_SPHDATA 13
#define TAG_KEY 14
#define TAG_DMOM 15
#define TAG_NODELEN 16
#define TAG_HMAX 17
#define TAG_GRAV_A 18
#define TAG_GRAV_B 19
#define TAG_DIRECT_A 20
#define TAG_DIRECT_B 21
#define TAG_HYDRO_A 22
#define TAG_HYDRO_B 23
#define TAG_NFORTHISTASK 24
#define TAG_PERIODIC_A 25
#define TAG_PERIODIC_B 26
#define TAG_PERIODIC_C 27
#define TAG_PERIODIC_D 28
#define TAG_NONPERIOD_A 29
#define TAG_NONPERIOD_B 30
#define TAG_NONPERIOD_C 31
#define TAG_NONPERIOD_D 32
#define TAG_POTENTIAL_A 33
#define TAG_POTENTIAL_B 34
#define TAG_DENS_A 35
#define TAG_DENS_B 36
#define TAG_LOCALN 37
#define TAG_BH_A 38
#define TAG_BH_B 39
#define TAG_SMOOTH_A 40
#define TAG_SMOOTH_B 41
#define TAG_ENRICH_A 42
#define TAG_CONDUCT_A 43
#define TAG_CONDUCT_B 44
#define TAG_FOF_A 45
#define TAG_FOF_B 46
#define TAG_FOF_C 47
#define TAG_FOF_D 48
#define TAG_FOF_E 49
#define TAG_FOF_F 50
#define TAG_FOF_G 51
#define TAG_HOTNGB_A 52
#define TAG_HOTNGB_B 53
#define TAG_SWAP 54
#define TAG_PM_FOLD 55
#define TAG_FOF_M 56
#define TAG_FOF_VX 1057
#define TAG_FOF_VY 1058
#define TAG_FOF_VZ 1059

#define TAG_SUBFIND_IO 57

#ifdef BG_SFR
#define TAG_STARDATA 60
#endif // BG_SFR

#define TAG_PDATA_SPH 70
#define TAG_KEY_SPH 71

#ifdef ADAPTGRAVSOFT
#define TAG_AGS_DENS_A 74
#define TAG_AGS_DENS_B 75
#endif // ADAPTGRAVSOFT

#ifdef WRITE_KEY_FILES
#define TAG_WRT_OFF 80
#endif // WRITE_KEY_FILES

#ifdef LT_STELLAREVOLUTION
#define TAG_PDATA_STARS 100
#define TAG_KEY_STARS (TAG_PDATA_STARS + 1)
#define TAG_METDATA (TAG_KEY_STARS + 1)
#define TAG_SE (TAG_METDATA + 1)
#define TAG_TRCK (TAG_SE + 1)
#define TAG_CCRIT (TAG_TRCK + 1)
#endif // LT_STELLAREVOLUTION

#ifdef CS_MODEL
#define TAG_STARDATA 60
#define TAG_PDATA_STARS 100
#define TAG_KEY_STARS (TAG_PDATA_STARS + 1)
#endif // CS_MODEL

#ifdef BLACK_HOLES
#define TAG_PDATA_BHS 120
#define TAG_KEY_BHS 121
#define TAG_BHDATA 122
#endif // BLACK_HOLES

#ifdef KD_ALTERNATIVE_GROUP_SORT
#define TAG_ALTSORT_GRP 130
#define TAG_ALTSORT_SUB 131
#define TAG_ALTSORT_IDS 132
#endif // KD_ALTERNATIVE_GROUP_SORT

#ifdef GM_MUPPI
#define TAG_MPPI 140
#define TAG_MPPIN_A 141
#define TAG_MPPIN_B 142
#define TAG_MPP_A 143
#endif // GM_MUPPI

#ifdef AXION_DM
#define TAG_AX_DENS_A 150
#define TAG_AX_DENS_B 151
#define TAG_AX_HYDRO_A 152
#define TAG_AX_HYDRO_B 153
#define TAG_PDATA_AX 154
#define TAG_KEY_AX 155
#define TAG_AXDATA 156
#endif // AXION_DM

#if GADGET_HYDRO == HYDRO_MFM
#define TAG_GRAD_A 160
#define TAG_GRAD_B 161
#define TAG_FLUX_A 162
#define TAG_FLUX_B 163
#define TAG_SLOPE_A 164
#define TAG_SLOPE_B 165
#endif // GADGET_HYDRO == HYDRO_MFM

#ifdef PXP
#define TAG_PXP_A 166
#define TAG_PXP_B 167
#endif // PXP

#ifdef LMB_SPECTRAL_CRs_DIFFUSION
#define TAG_CR_A 501
#define TAG_CR_B 502
#endif // LMB_SPECTRAL_CRs_DIFFUSION

#endif // TAGS_HPP
