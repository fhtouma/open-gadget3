/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief This header file contains the declaration for the variable types managing the precision of the code.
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

#ifndef PRECISION_HPP
#define PRECISION_HPP

#include "../gadgetconfig.hpp"
#include "../CodeBase/switches.hpp"
#include <limits>
#include <mpi.h>

typedef int sort_type;
#define sizesort sizeof(sort_type)

#ifndef LONGIDS
typedef unsigned int MyIDType;
#else // LONGIDS
typedef unsigned long long MyIDType;
#endif // LONGIDS

#ifndef DOUBLEPRECISION /* default is single-precision */
typedef float MyFloat;
typedef float MyDouble;
typedef float MyLongDouble;
typedef double MyAtLeastDouble;
const MPI_Datatype MPI_MyFloat = MPI_FLOAT;
#elif (DOUBLEPRECISION + 0) == 1 /* everything double-precision, more memory but faster */
typedef double MyFloat;
typedef double MyDouble;
typedef double MyLongDouble;
typedef double MyAtLeastDouble;
const MPI_Datatype MPI_MyFloat = MPI_DOUBLE;
#elif (DOUBLEPRECISION + 0) == 2 /* everything long double-precision */
typedef long double MyFloat;
typedef long double MyDouble;
typedef long double MyLongDouble;
typedef long double MyAtLeastDouble;
const MPI_Datatype MPI_MyFloat = MPI_LONG_DOUBLE;
#elif (DOUBLEPRECISION + 0) ==                                                                                         \
    3 /* light weighted mixed precision, very low memory, only Pos, accelerations, and local variables are double */
typedef float MyFloat;
typedef float MyDouble;
typedef double MyLongDouble;
typedef double MyAtLeastDouble;
const MPI_Datatype MPI_MyFloat = MPI_FLOAT;
#elif (DOUBLEPRECISION + 0) == 4 /* true mixed precision, moderate memory, all precisions as declared */
typedef float MyFloat;
typedef double MyDouble;
typedef long double MyLongDouble;
typedef double MyAtLeastDouble;
const MPI_Datatype MPI_MyFloat = MPI_FLOAT;
#elif (DOUBLEPRECISION + 0) == 5 /* same as 3, but including long double as best precission */
typedef float MyFloat;
typedef double MyDouble;
typedef long double MyLongDouble;
typedef long double MyAtLeastDouble;
const MPI_Datatype MPI_MyFloat = MPI_FLOAT;
#elif (DOUBLEPRECISION + 0) == -1 /* forcing everything to FLOAT (only use for testing!) */
typedef float MyFloat;
typedef float MyDouble;
typedef float MyLongDouble;
typedef float MyAtLeastDouble;
const MPI_Datatype MPI_MyFloat = MPI_FLOAT;
#else /* Not allowd any longer! */
#error DOUBLEPRECISSION has to be a value -1 or between 1 and 5 if set !
#endif // DOUBLEPRECISION

#if (((DOUBLEPRECISION + 0) == 1) || ((DOUBLEPRECISION + 0) == 2))
#define FLOAT_IS_DOUBLE
#endif // (((DOUBLEPRECISION+0)==1) || ((DOUBLEPRECISION+0)==2))

static const MyFloat smallest_float = std::numeric_limits<MyFloat>::min();
static const MyFloat small_float = 8 * smallest_float;

#ifdef OUTPUT_IN_DOUBLEPRECISION
typedef double MyOutputFloat;
#else // OUTPUT_IN_DOUBLEPRECISION
typedef float MyOutputFloat;
#endif // OUTPUT_IN_DOUBLEPRECISION

#ifdef INPUT_IN_DOUBLEPRECISION
typedef double MyInputFloat;
#else // INPUT_IN_DOUBLEPRECISION
typedef float MyInputFloat;
#endif // INPUT_IN_DOUBLEPRECISION

#ifdef ENLARGE_DYNAMIC_RANGE_IN_TIME
typedef long long integertime;
#define TIMEBINS 60
#define TIMEBASE                                                                                                       \
    (((long long)1) << TIMEBINS) /*!< The simulated timespan is mapped onto the integer interval [0,TIMESPAN],         \
                                  *   where TIMESPAN needs to be a power of 2.                                         \
                                  */
#else // ENLARGE_DYNAMIC_RANGE_IN_TIME
#define TIMEBINS 29
#define TIMEBASE                                                                                                       \
    (1 << TIMEBINS) /*!< The simulated timespan is mapped onto the integer interval [0,TIMESPAN],                      \
                     *   where TIMESPAN needs to be a power of 2. Note that (1<<28) corresponds                        \
                     *   to 2^29                                                                                       \
                     */
typedef int integertime;
#endif // ENLARGE_DYNAMIC_RANGE_IN_TIME

typedef unsigned long long peanokey;

#ifdef GDE_BIGFLOAT
#include "bigfloat.h"
typedef BigFloat MyBigFloat;
extern int xErrNo;
#else // GDE_BIGFLOAT
typedef MyDouble MyBigFloat;
#endif // GDE_BIGFLOAT

#endif // PRECISION_HPP
