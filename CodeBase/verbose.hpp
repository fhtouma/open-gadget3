/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief This file contains the macros for the VERBOSE and ENDRUN outputs.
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

#ifndef VERBOSE_HPP
#define VERBOSE_HPP

#include <cstdio>

// forward declare the function here, so we can use it whenever this file is used, independent of proto.hpp
void Endrun(int do_output, const char *, const char *, const int, const char *, ...);

// Nitya we want output from all ranks during DEBUG, so removing  VERBOSE_DEFAULT_CONDITION from check
#ifdef INTEL_ALL_RANKS
#define VERBOSE_DEFAULT_CONDITION 1
#else // INTEL_ALL_RANKS
#define VERBOSE_DEFAULT_CONDITION ThisTask == 0
#endif // INTEL_ALL_RANKS

#define VERBOSE_OUTPUT(f_, ...)                                                                                        \
    do                                                                                                                 \
    {                                                                                                                  \
        printf((f_), ##__VA_ARGS__);                                                                                   \
        printf("\n");                                                                                                  \
        fflush(stdout);                                                                                                \
    } while (0)

#define VERBOSE(level, f_, ...)                                                                                        \
    if constexpr (level <= Verbose_Level)                                                                              \
        if (VERBOSE_DEFAULT_CONDITION)                                                                                 \
    VERBOSE_OUTPUT(f_, ##__VA_ARGS__)

#define VERBOSE_ALL(level, f_, ...)                                                                                    \
    if constexpr (level <= Verbose_Level)                                                                              \
    VERBOSE_OUTPUT(f_, ##__VA_ARGS__)

#define VERBOSE_IF(condition, level, f_, ...)                                                                          \
    if (condition)                                                                                                     \
    VERBOSE(level, f_, ##__VA_ARGS__)

#define VERBOSE_IF_ALL(condition, level, f_, ...)                                                                      \
    if (condition)                                                                                                     \
    VERBOSE_ALL(level, f_, ##__VA_ARGS__)

// Endrun macros
#define ENDRUN_OUTPUT(output_condition, f_, ...)                                                                       \
    Endrun(output_condition, __FUNCTION__, __FILE__, __LINE__, (f_), ##__VA_ARGS__)

#define ENDRUN(f_, ...) ENDRUN_OUTPUT((ThisTask == 0), f_, ##__VA_ARGS__)

#define ENDRUN_ANY(f_, ...) ENDRUN_OUTPUT(1, f_, ##__VA_ARGS__)

#define ENDRUN_IF(condition, f_, ...)                                                                                  \
    if (condition)                                                                                                     \
    ENDRUN_OUTPUT(1, f_, ##__VA_ARGS__)

#endif // VERBOSE_HPP
