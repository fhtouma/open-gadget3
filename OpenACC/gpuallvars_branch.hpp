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

#ifndef GPUALLVARS_H
#define GPUALLVARS_H

#define STRINGIFY(a) #a
#define ACC_APPLY_PRAGMA(...)                                                                                          \
    do                                                                                                                 \
    {                                                                                                                  \
        VERBOSE(1, STRINGIFY(__VA_ARGS__));                                                                            \
        _Pragma(STRINGIFY(__VA_ARGS__))                                                                                \
    } while (0)

#ifdef ACC_OPENACC
#define ACC_PRAGMA(...) ACC_APPLY_PRAGMA(acc __VA_ARGS__)
#ifdef ACC_ASYNC
#define ACC_ASYNC1 async(1)
#else // ACC_ASYNC
#define ACC_ASYNC1
#endif // ACC_ASYNC

#elif defined(ACC_NONE)
#define ACC_PRAGMA(...)
#define ACC_ASYNC1
#elif defined(ACC_OPENMP)
#define ACC_PRAGMA(...) ACC_APPLY_PRAGMA(omp __VA_ARGS__)
#ifdef ACC_ASYNC
#define ACC_ASYNC1 nowait
#else // ACC_ASYNC
#define ACC_ASYNC1
#endif // ACC_ASYNC

#else // ACC_OPENACC
#error "please define ACC_OPENACC or ACC_NONE or ACC_OPENMP"
#endif // ACC_OPENACC

#if defined(ACC_OPENACC)

#define ACC_UPDATE_DEVICE(...) update device(__VA_ARGS__)
#define ACC_IF(condition, ...) __VA_ARGS__ if (condition)
#define ACC_ENTER(...) enter data __VA_ARGS__
#define ACC_EXIT(...) exit data __VA_ARGS__
#define ACC_CREATE(...) create(__VA_ARGS__)
#define ACC_DELETE(...) delete (__VA_ARGS__)

#elif defined(ACC_OPENMP)

#define ACC_UPDATE_DEVICE(...) target update to(__VA_ARGS__)
#define ACC_IF(condition, ...) __VA_ARGS__ if (condition)
#define ACC_ENTER(...) target enter data __VA_ARGS__
#define ACC_EXIT(...) target exit data __VA_ARGS__
#define ACC_CREATE(...) map(alloc : __VA_ARGS__)
#define ACC_DELETE(...)                                                                                                \
    map(delete : __VA_ARGS__) // there is no delete pragma in omp, added the delete clause to  map Nitya

#endif // ACC_OPENMP

// Nitya
#ifdef ACC_OPENMP
#pragma omp declare target
#endif // ACC_OPENMP
extern double costTotal;
#ifdef ACC_OPENMP
#pragma omp end declare target
#endif // ACC_OPENMP

#ifdef ACC_OPENACC
#pragma acc declare create(costTotal)
#endif // ACC_OPENACC

#ifdef C_SIMPLE
extern
#endif // C_SIMPLE
    struct gravity_walkdata
{
    MyLongDouble Pos[3];
    short int Type;
    MyFloat Mass;
    MyFloat OldAcc;
    short int TimeBin;
    MyFloat Hsml;
#ifdef ACC_ID
    int particle_index;
    MyIDType ID;
#endif // ACC_ID
};

#ifdef C_SIMPLE
extern
#endif // C_SIMPLE
    struct AccAll
{
    int no_tree_flag;
    int wrong_next_node_flag;
    int inside_data_region;
    int len_nextnode;
    int len_nodes_base;
    struct NODE *nodes_base_pointer;
    struct extNODE *extnodes_base_pointer;
    struct gravity_walkdata *walklitep_pointer;
    int *nextnode_pointer;
    int *active_particle_list_pointer;
    int last_numpart;
    int *walk_lite_p_pointer;
    int go_gpu;
    int entered_gpu;
    int *SpeciesPos_pointer;
    int *SpeciesIdx_pointer;
#ifdef ACC_OPENMP
    int len_nodes_base_old;
    int alloc_walklite;
    int alloc_activepartlist;
    int alloc_litedin;
    int alloc_litedout;
    int alloc_dapl;
    int update_walklitep;
#endif // ACC_OPENMP
#ifdef LT_STELLAREVOLUTION
    double *Acc_SFs_PDT_pointer;
    SF_Type *SFs_pointer;
    double *CoolZvalue_pointer;
#endif // LT_STELLAREVOLUTION
    int should_drift;
    int is_primary_loop_on_accelerator;
    // Nitya - keep track of old value
};

#ifdef LT_STELLAREVOLUTION
// Nitya
#ifdef ACC_OPENMP
#pragma omp declare target
#endif // ACC_OPENMP
extern double *Acc_SFs_PhysDensThresh_table;
#ifdef ACC_OPENMP
#pragma omp end declare target
#endif // ACC_OPENMP

#ifdef ACC_OPENACC
#pragma acc declare create(Acc_SFs_PhysDensThresh_table)
// #pragma acc routine
// double *set_metallicities_gpu(int i, double *Metallicities, double dens_to_phys_fact, struct densdata_in *SphP,
// struct gravity_walkdata*P);
#pragma acc routine
#endif // ACC_OPENACC
// Nitya - declare target for function get_PhysDensThresh_gpu
#ifdef ACC_OPENMP
#pragma omp declare target
#endif // ACC_OPENMP
double INLINE_FUNC get_PhysDensThresh_gpu(int i);
#ifdef ACC_OPENMP
#pragma omp end declare target
#endif // ACC_OPENMP

#endif // LT_STELLAREVOLUTION

void update_openacc_structures(void);
void update_walk_lite_p(void);
void update_openacc_APL_exit();
void openacc_setup_gravity(void);
void update_openacc_structures_exit(void);
void update_openacc_structures_enter(void);
void update_openacc_walklite_exit(void);

extern struct gravity_walkdata *WalkLiteP;
#ifdef ACC_OPENACC
#pragma acc declare create(WalkLiteP)
#endif // ACC_OPENACC
extern struct AccAll acc_all;

#define UCC unsigned char *
#define UC unsigned char
#define memset_gpu(dest, val, len)                                                                                     \
    {                                                                                                                  \
        UCC _dest = (UCC)(dest);                                                                                       \
        UC _val = (UC)(val);                                                                                           \
        size_t _len = (len);                                                                                           \
        while (_len-- > 0)                                                                                             \
        {                                                                                                              \
            *_dest++ = _val;                                                                                           \
        }                                                                                                              \
    }
#define memcpy_gpu(dest, src, len)                                                                                     \
    {                                                                                                                  \
        UCC _src = (UCC)(src);                                                                                         \
        UCC _dest = (UCC)(dest);                                                                                       \
        size_t _len = (len);                                                                                           \
        while (_len-- > 0)                                                                                             \
        {                                                                                                              \
            *_dest++ = *_src++;                                                                                        \
        }                                                                                                              \
    }

inline void openacc_gravity_drift(int &is_primary_loop_on_accelerator, int &should_drift)
{

    VERBOSE(3, "going to drift!");

    VERBOSE(3, "going to drift!");
    // we only drift if it is a large timestep, otherwise drifting goes as usual
    if (acc_all.go_gpu)
    {
#pragma omp parallel for
        for (int il = 0; il < NActivePart; il++)
        {
            ProcessedFlag[ActiveParticleList[il]] = 0;
        }

        VERBOSE(3, "going to drift!");
        is_primary_loop_on_accelerator = 1;
        should_drift = 0;
#pragma omp parallel for
        for (int no = All.MaxPart; no < All.MaxPart + Numnodestree; no++)
        {
            force_drift_node(no, All.Ti_Current);
        }
#pragma omp parallel for
        for (int counter = 0; counter < NumPart; counter++)
        {
            if (P[counter].Ti_current != All.Ti_Current)
            {
                drift_particle(counter, All.Ti_Current);
            }
        }

        update_walk_lite_p();

        update_openacc_structures();
    }
    acc_all.should_drift = should_drift;
    acc_all.is_primary_loop_on_accelerator = is_primary_loop_on_accelerator;
}

#endif // GPUALLVARS_H
