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

#include "../CodeBase/allvars.hpp"

#ifdef SUBFIND
#include "subfind.hpp"
#include "fof.hpp"

int Ncollective;
int MaxNsubgroups;
int Nsubgroups;
int TotNsubgroups;

#ifdef SUBFIND_COUNT_BIG_HALOS
int Nbiggroups;
int TotNbiggroups;
#endif // SUBFIND_COUNT_BIG_HALOS

int *grouptasks, ntaskspergroup;
int SubThisTask, SubNTask, color, ncolors;
MPI_Comm SUB_COMM;

#ifdef LT_ADD_GAL_TO_SUB
int bc_use_index[LT_ADD_GAL_TO_SUB];
char bc_name[LT_ADD_GAL_TO_SUB][2];
double CB07_used_lumdist, H0Filters, OMFilters, OLFiletrs;
#endif // LT_ADD_GAL_TO_SUB

struct subgroup_properties *SubGroup;

struct nearest_r2_data *R2Loc;

struct nearest_ngb_data *NgbLoc;

struct r2data *R2list;

// struct nearest_ngb_data *NgbLoc;
// struct nearest_r2_data *R2Loc;

MyFloat *Dist2list;
#endif // SUBFIND
