/**
 * @file
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief This file contains value checks for switches for the code.
 *
 * This files contains checks for the switches, that control the code.
 * Add checks here with corresponding directives to make sure that they
 * are set to a valid value.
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

#ifndef SWITCHES_CHECK_HPP
#define SWITCHES_CHECK_HPP

#include <cstring>
#include "allvars.hpp"

static_assert(VERBOSE_LEVEL >= 0, "VERBOSE_LEVEL must be provided with a value larger than or equal to 0\n");

#ifdef LONG_X
static_assert(LONG_X >= 0, "LONG_X must be provided with a value larger than or equal to 0\n");
#endif // LONG_X

#ifdef LONG_Y
static_assert(LONG_Y >= 0, "LONG_Y must be provided with a value larger than or equal to 0\n");
#endif // LONG_Y

#ifdef LONG_Z
static_assert(LONG_Z >= 0, "LONG_Z must be provided with a value larger than or equal to 0\n");
#endif // LONG_Z

#ifdef DOUBLEPRECISION
static_assert(DOUBLEPRECISION >= 0, "DOUBLEPRECISION must be provided with a value larger than or equal to 0\n");
#endif // DOUBLEPRECISION

#if GADGET_HYDRO == HYDRO_MFM
#ifdef DOUBLEPRECISION
static_assert((DOUBLEPRECISION + 1) == 1 || (DOUBLEPRECISION + 1) == 2 || EXPERT_LEVEL >= 42,
              "DOUBLEPRECISION with MFM must be set to 1 or 2\n");
#else // DOUBLEPRECISION
static_assert(EXPERT_LEVEL >= 42, "DOUBLEPRECISION with MFM must be set to 1 or 2\n");
#endif // DOUBLEPRECISION
#endif // GADGET_HYDRO == HYDRO_MFM

#ifdef HIGH_ART_VISC_START
static_assert(High_Art_Visc_Start >= 0, "HIGH_ART_VISC_START must be provided a value larger or equal to 0\n");
#endif // HIGH_ART_VISC_START

#ifdef KD_RESTRICT_MAXVEL
static_assert(KD_RESTRICT_MAXVEL >= 0, "KD_RESTRICT_MAXVEL must be provided with a value larger than 0\n");
#endif // KD_RESTRICT_MAXVEL

#ifdef PMGRID
static_assert(PMGRID >= 0, "PMGRID must be provided with a value larger than 0\n");
#endif // PMGRID

#ifdef PLACEHIGHRESREGION
static_assert(PLACEHIGHRESREGION >= 0, "PLACEHIGHRESREGION must be provided with a value larger than 0");
#endif // PLACEHIGHRESREGION

#ifdef ENLARGEREGION
static_assert(ENLARGEREGION >= 0, "ENLARGEREGION must be provided with a value larger than 0\n");
#endif // ENLARGEREGION

#ifdef HIGHRES_PMGRID
static_assert(HIGHRES_PMGRID >= 0, "HIGHRES_PMGRID must be provided with a value larger than 0\n");
#endif // HIGHRES_PMGRID

#ifdef LT_MAX_TEMP_FEEDBACK
static_assert(LT_MAX_TEMP_FEEDBACK >= 0, "LT_MAX_TEMP_FEEDBACK must be provided with a value larger than 0\n");
#endif // LT_MAX_TEMP_FEEDBACK

#ifdef LT_NMet
static_assert(LT_NMet >= 0, "LT_NMet must be provided with a value larger than 0\n");
#endif // LT_NMet

#ifdef LT_WIND_VELOCITY
static_assert(LT_WIND_VELOCITY >= 0, "LT_WIND_VELOCITY must be provided with a value larger than 0\n");
#endif // LT_WIND_VELOCITY

#ifdef KD_DEBUG_SMALL_TIMESTEPS
static_assert(KD_DEBUG_SMALL_TIMESTEPS >= 0, "KD_DEBUG_SMALL_TIMESTEPS must be provided with a value larger than 0\n");
#endif // KD_DEBUG_SMALL_TIMESTEPS

#ifdef TIME_DEP_ART_VISC
static_assert((TIME_DEP_ART_VISC + 0) >= 0, "TIME_DEP_ART_VISC has to be set to 0, 1 or 2");
static_assert((TIME_DEP_ART_VISC + 0) <= 2, "TIME_DEP_ART_VISC has to be set to 0, 1 or 2");
#endif // TIME_DEP_ART_VISC

#ifdef AVERAGE_ART_VISC
static_assert(Average_Art_Visc >= 0, "AVERAGE_ART_VISC has to be set between 0 and 4");
static_assert(Average_Art_Visc <= 4, "AVERAGE_ART_VISC has to be set between 0 and 4");
#endif // AVERAGE_ART_VISC

#ifdef WAKEUP
static_assert(WAKEUP >= 0, "WAKEUP has to be set to a value >= 0");
#endif // WAKEUP

#ifdef TIME_DEP_ART_COND
static_assert(TIME_DEP_ART_COND >= 0, "TIME_DEP_ART_COND has to be set to a value >= 0");
#ifndef ARTIFICIAL_CONDUCTIVITY
static_assert(1 < 0, "TIME_DEP_ART_COND needs ARTIFICIAL_CONDUCTIVITY to be defined");
#endif // ARTIFICIAL_CONDUCTIVITY
#endif // TIME_DEP_ART_COND

#ifdef TIME_DEP_ART_COND_GSMOOTH
#ifndef ARTIFICIAL_CONDUCTIVITY
static_assert(1 < 0, "TIME_DEP_ART_COND_GSMOOTH needs ARTIFICIAL_CONDUCTIVITY to be defined");
#endif // ARTIFICIAL_CONDUCTIVITY
#ifndef TIME_DEP_ART_COND
static_assert(1 < 0, "TIME_DEP_ART_COND_GSMOOTH needs TIME_DEP_ART_COND to be defined");
#endif // TIME_DEP_ART_COND
#endif // TIME_DEP_ART_COND_GSMOOTH

#ifdef TIME_DEP_MAGN_DISP
static_assert(TIME_DEP_MAGN_DISP >= 0, "TIME_DEP_ART_COND has to be set to 0, 1, 2 or 3");
static_assert(TIME_DEP_MAGN_DISP <= 3, "TIME_DEP_ART_COND has to be set to 0, 1, 2 or 3");
#ifndef ARTIFICIAL_MAGNETIC_DISSIPATION
static_assert(1 < 0, "TIME_DEP_MAGN_DISP needs ARTIFICIAL_MAGNETIC_DISSIPATION to be defined");
#endif // ARTIFICIAL_MAGNETIC_DISSIPATION
#endif // TIME_DEP_MAGN_DISP

#ifdef FOF
#ifndef DENSITY_SPLIT_BY_TYPE
static_assert(1 < 0, "FOF needs DENSITY_SPLIT_BY_TYPE to be defined");
#endif // DENSITY_SPLIT_BY_TYPE
#endif // FOF

#if (Multipledomains < 16)
#warning "You are using a value for MULTIPLEDOMAINS that is smaller than 16. This is not recommended."
#endif // MULTIPLEDOMAINS

#ifdef GM_MUPPI

#ifndef LT_STELLAREVOLUTION
static_assert(1 < 0, "GM_MUPPI needs LT_STELLAREVOLUTION to be defined");
#endif // LT_STELLAREVOLUTION
#ifndef COOLING
static_assert(1 < 0, "GM_MUPPI needs COOLING to be defined");
#endif // LT_STELLAREVOLUTION
#ifndef SFR
static_assert(1 < 0, "GM_MUPPI needs SFR to be defined");
#endif // LT_STELLAREVOLUTION

#if defined(_OPENMP) && (defined(MV_AGNMUPPI_OUTPUT) || defined(COUNT_PARTICLES_IN_CONE))
static_assert(1 < 0,
              "You can't have OPENMP with MV_AGNMUPPI_OUTPUT or COUNT_PARTICLES_IN_CONE, they are debug options.");
#endif

#if defined(MV_GM_AGNMUPPI) && !defined(BLACK_HOLES)
static_assert(1 < 0, "MV_GM_AGNMUPPI requires BLACK_HOLES");
#endif // defined(MV_GM_AGNMUPPI) && !defined(BLACK_HOLES)

#if defined(MV_GM_AGNMUPPI_OUTPUT) && !defined(MV_GM_AGNMUPPI)
static_assert(1 < 0, "MV_GM_AGNMUPPI_OUTPUT requires MV_GM_AGNMUPPI");
#endif //  defined(MV_GM_AGNMUPPI_OUTPUT) && !defined(MV_GM_AGNMUPPI)

#endif // GM_MUPPI

#endif // SWITCHES_CHECK_HPP
