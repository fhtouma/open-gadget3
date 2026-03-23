/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief This file contains various global variables.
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

#ifndef CHEMISTRY_HPP
#define CHEMISTRY_HPP

#include <math.h>

#define N_data_dumps 50
#define N_pts_bound 7
#define N_nu_base 200
#define N_nu_bound 12
#define N_T 1000
#define N_nu N_nu_base + N_nu_bound *N_pts_bound /*  284 */

/* ----- Set various cutoff values in eV. */
#define e24 13.6
#define e25 54.4
#define e26 24.6
#define e27 0.755
#define e28a 2.65
#define e28b 11.27
#define e28c 21.0
#define e29a 15.42
#define e29b 16.5
#define e29c 17.7
#define e30a 30.0
#define e30b 70.0

/* ----- Declare some control parameters. */
#define H_flag 1 /*   .TRUE. */
#define He_flag 1 /*   .TRUE. */
#define H2_flag 1 /*   .TRUE. */

#ifdef UM_CHEMISTRY
#define D_flag 1 /*   .TRUE. */
#endif // UM_CHEMISTRY

#define species_flag 1 /*   .TRUE. */
#define opt_thin_flag 1 /*   .TRUE. */
#define rad_flag 1 /*   .TRUE. */
#define energy_flag 1 /*   .TRUE. */
#define H2_shield_flag 1 /*   .TRUE. */

#define k1_flag H_flag
#define k2_flag H_flag
#define k3_flag He_flag
#define k4_flag He_flag
#define k5_flag He_flag
#define k6_flag He_flag
#define k7_flag H_flag
#define k8_flag H_flag *H2_flag
#define k9_flag H_flag *H2_flag
#define k10_flag H_flag *H2_flag
#define k11_flag H_flag *H2_flag
#define k12_flag H_flag *H2_flag
#define k13_flag H_flag *H2_flag
#define k14_flag H_flag *H2_flag
#define k15_flag H_flag *H2_flag
#define k16_flag H_flag *H2_flag
#define k17_flag H_flag *H2_flag
#define k18_flag H_flag *H2_flag
#define k19_flag H_flag *H2_flag
#define k20_flag H_flag *H2_flag
#define k21_flag H_flag *H2_flag
#define k24_flag H_flag *rad_flag
#define k25_flag He_flag *rad_flag
#define k26_flag He_flag *rad_flag
#define k27_flag H_flag *H2_flag *rad_flag
#define k28_flag H_flag *H2_flag *rad_flag
#define k29_flag H_flag *H2_flag *rad_flag
#define k30_flag H_flag *H2_flag *rad_flag
#define k31_flag H_flag *H2_flag *rad_flag

#endif // CHEMISTRY_HPP
