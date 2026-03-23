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
#include "../CodeBase/proto.hpp"
#include "gpuallvars_branch.hpp"

struct gravity_walkdata *WalkLiteP;

int NodesSize;
// #pragma acc declare create(NodesSize);

struct AccAll acc_all = {.no_tree_flag = 0,
                         .wrong_next_node_flag = 0,
                         .inside_data_region = 0,
                         .len_nextnode = -1,
                         .len_nodes_base = -1,
                         .last_numpart = -1,
                         .go_gpu = -1,
                         .entered_gpu = 0,
#ifdef ACC_OPENMP
                         .len_nodes_base_old = 0,
                         .alloc_walklite = 0,
                         .alloc_activepartlist = 0,
                         .alloc_litedin = 0,
                         .alloc_litedout = 0,
                         .alloc_dapl = 0,
#endif // ACC_OPENMP

#ifdef LT_STELLAREVOLUTION
                         .SFs_pointer = NULL
#endif // LT_STELLAREVOLUTION
};

#ifdef LT_STELLAREVOLUTION

#ifdef ACC_OPENMP // Nitya - scalars need not be allocated
#define OTHER_OPTIONS                                                                                                  \
    WalCool_n_Ab, SpeciesIdx [0:LT_NMet], SpeciesPos [0:WalCool_n_Ab], CoolZvalue [0:ZBins],                           \
    Acc_SFs_PhysDensThresh_table [0:SFs_dim * ZBins], SFs [0:SFs_dim]
#define OTHER_EXIT                                                                                                     \
    , SpeciesIdx [0:LT_NMet], SpeciesPos [0:WalCool_n_Ab], CoolZvalue [0:ZBins],                                       \
    Acc_SFs_PhysDensThresh_table [0:SFs_dim * ZBins], SFs [0:SFs_dim]

#else // ACC_OPENACC

#define OTHER_OPTIONS                                                                                                  \
    NodesSize, WalCool_n_Ab, ZBins, SpeciesIdx [0:LT_NMet], SpeciesPos [0:WalCool_n_Ab], CoolZvalue [0:ZBins],         \
    Acc_SFs_PhysDensThresh_table [0:SFs_dim * ZBins], SFs [0:SFs_dim]
#define OTHER_EXIT                                                                                                     \
    , acc_all.SpeciesIdx_pointer, acc_all.SpeciesPos_pointer, acc_all.CoolZvalue_pointer, acc_all.Acc_SFs_PDT_pointer, \
        acc_all.SFs_pointer
#endif // ACC_OPENMP
#else // LT_STELLAREVOLUTION
#define OTHER_OPTIONS NodesSize,
#define OTHER_EXIT
#endif // LT_STELLAREVOLUTION

#ifdef ACC
int AccErrorCode = 0;
#endif // ACC

#ifdef LT_STELLAREVOLUTION
double *Acc_SFs_PhysDensThresh_table;
#define SFs_PhysDensThresh(i, j) Acc_SFs_PhysDensThresh_table[i * ZBins + j]

/**
 * @brief Computes the physical density threshold for star formation on the GPU.
 *
 * This function retrieves the star formation index and IMF (Initial Mass Function)
 * index for the given particle `i`, and calculates the physical density threshold
 * (`myPhysDensThresh`) based on metallicity-dependent star formation models, if applicable.
 * The function performs interpolation when the threshold depends on metallicity values.
 *
 * @param i The particle index for which to compute the physical density threshold.
 *
 * @return The computed physical density threshold for star formation.
 */
double INLINE_FUNC get_PhysDensThresh_gpu(int i)
{
    double myPhysDensThresh;
    int mySFi, myIMFi, flag;
    double Zcool, p;

    get_SF_index(i, &mySFi, &myIMFi);

    if (SFs[mySFi].SFTh_Zdep)
    {
        /*
                                                                                                    if the effective
           model is allowed to depend on metallicity, thresholds and evaporation factors differ for different Z.
        */
        getindex(&CoolZvalue[0], 0, ZBins - 1, &Zcool, &flag);

        if (flag == 0 || flag == ZBins - 1)
        {
            SFs_PhysDensThresh(mySFi, flag);
        }
        else
        {
            p = (Zcool - CoolZvalue[flag + 1]) / (CoolZvalue[flag + 1] - CoolZvalue[flag]);
            /* interpolate */
            myPhysDensThresh = SFs_PhysDensThresh(mySFi, flag) * (1 - p) + SFs_PhysDensThresh(mySFi, flag + 1) * p;
        }
    }
    else
    {
        myPhysDensThresh = SFs_PhysDensThresh(mySFi, 0);
    }

    return (myPhysDensThresh);
}
#endif // LT_STELLAREVOLUTION

/**
 * @brief Updates OpenACC structures and manages transitions between CPU and GPU.
 *
 * This function checks the current status of the OpenACC data structures and determines
 * whether to enter or exit the GPU data region based on the flags and conditions. It ensures
 * that the necessary tree structures are set, and handles potential errors related to
 * restarts or incorrect configurations.
 */
void update_openacc_structures(void)
{
    NodesSize = Numnodestree;
    VERBOSE(3, "inside data region? %d - notree flag=%d", acc_all.inside_data_region, acc_all.no_tree_flag);
    if (acc_all.no_tree_flag < 0 || acc_all.len_nodes_base < 0)
    {
        ENDRUN("Lenght of the Tree is not set. I Never tested the code with restart. \n Probably viriables Acc* must "
               "be set in restart.c if the tree is not rebuilt on runtime. notreeflag = %d, len_nodes_base=%d",
               acc_all.no_tree_flag, acc_all.len_nodes_base);
    }

    // dump_memory_table();
    if (acc_all.go_gpu)
    {
        if (acc_all.inside_data_region)
        {
            update_openacc_structures_exit();
        }
        update_openacc_structures_enter();
    }
}

/**
 * @brief Prepares and enters the GPU data region, updating OpenACC structures.
 *
 * This function initializes and transfers key data structures (such as particle arrays,
 * tree nodes, and force tables) to the GPU for computation. It checks and sets necessary
 * flags, ensuring consistency between the CPU and GPU environments. If tree rebuilding
 * is required, it handles the associated pointers and updates them accordingly.
 */
void update_openacc_structures_enter(void)
{
    NodesSize = Numnodestree;

#ifdef ACC_OPENACC
    VERBOSE(3, "================> acc enter data NumPart=%d", NumPart);
#elif defined(ACC_OPENMP)
    VERBOSE(3, "================> OpenMP enter data NumPart=%d NumPartOld=%d", NumPart, NumPartOld);
#endif // ACC_OPENACC

    acc_all.len_nextnode = (All.MaxPart + NTopnodes);
    acc_all.len_nodes_base = (MaxNodes + 1);

#ifdef ACC_OPENACC
    ACC_PRAGMA(ACC_ENTER(ACC_CREATE(WalkLiteP [0:NumPart], ActiveParticleList [0:NumPart])));
#elif defined(ACC_OPENMP)
    // Nitya - removed scalars, update is enough
    // Nitya - check if the older value of NumPart is geq than the new one, we could keep the data on the GPU as it is
    // and update NumPart elements. If its lesser, so allocate the data.
    // Starting with WalkLiteP and ActiveParticleList[0:NumPart] as of now
    if (GpuWalkLitePAlloc)
    {
        // Check if we had already allocated this earlier, if so delete that and then do the reallocation
        // This will only be for the first time we enter into the loop
        // Even if we are using target_alloc_host, we need to do the mapp alloc and update to the device
        // #if !defined(ACC_HOST)
        if (acc_all.alloc_walklite == 1)
        {
            VERBOSE(3, "Deleting WalkLiteP %d old %d numpart ", NumPartOld, NumPart);
        }

        acc_all.alloc_walklite = 1;
        ACC_PRAGMA(ACC_ENTER(ACC_CREATE(WalkLiteP [0:NumPartOld])));
        // #endif //acc_host

        WalkLitePAlloc = 1;
        GpuWalkLitePAlloc = 0;
        acc_all.update_walklitep = 0; // To keep a track of whether the array has been updated.
    }

    // ActiveParticleList[0:NumPart]
    if (GpuAPLAlloc)
    {
        // Check if we had already allocated this earlier, if so delete that and then do the reallocation
        // This will only be for the first time we enter into the loop
        // Even if we are using target_alloc_host, we need to do the mapp alloc and update to the device
        // #if !defined(ACC_HOST)
        if (acc_all.alloc_activepartlist == 1)
        {
            VERBOSE(3, "Deleting APL %d old %d numpart ", APLNumPartOld, All.MaxPart);
        }

        acc_all.alloc_activepartlist = 1;
        ACC_PRAGMA(ACC_ENTER(ACC_CREATE(ActiveParticleList [0:APLNumPartOld])));
        // #endif //acc_host

        GpuAPLAlloc = 0;
    }

#endif // ACC_OPENACC

    ACC_PRAGMA(ACC_ENTER(ACC_CREATE(Extnodes_base [0:acc_all.len_nodes_base], Nextnode [0:acc_all.len_nextnode],
                                    Nodes_base [0:acc_all.len_nodes_base], shortrange_table [0:NTAB],
                                    shortrange_table_potential [0:NTAB], OTHER_OPTIONS)));
    /*
#ifdef ACC_OPENACC
#ifdef PERIODIC
    ACC_PRAGMA(ACC_ENTER(ACC_CREATE(boxHalf, boxSize, fac_intp, fcorrx, fcorry, fcorrz, potcorr)));
#ifdef LONG_X
    ACC_PRAGMA(ACC_ENTER(ACC_CREATE(boxHalf_X, boxSize_X)));
#endif // LONG_X
#ifdef LONG_Y
    ACC_PRAGMA(ACC_ENTER(ACC_CREATE(boxHalf_Y, boxSize_Y)));
#endif // LONG_Y
#ifdef LONG_Z
    ACC_PRAGMA(ACC_ENTER(ACC_CREATE(boxHalf_Z, boxSize_Z)));
#endif // LONG_Z
#endif
    ACC_PRAGMA(ACC_ENTER(ACC_CREATE(All, ThisTask, TakeLevel, MaxNodes, Numnodestree, NActivePart, AccErrorCode,
NumPart))); #endif // ACC_OPENACC
    */

    acc_all.entered_gpu = 1;

    VERBOSE(3, "updating device");
#ifdef ACC_OPENACC
    ACC_PRAGMA(ACC_UPDATE_DEVICE(NodesSize));
#endif // ACC_OPENACC

    ACC_PRAGMA(ACC_UPDATE_DEVICE(ActiveParticleList [0:NActivePart]));
    ACC_PRAGMA(ACC_UPDATE_DEVICE(WalkLiteP [0:NumPart]));
    ACC_PRAGMA(ACC_UPDATE_DEVICE(Extnodes_base[:acc_all.len_nodes_base]));
    ACC_PRAGMA(ACC_IF(acc_all.no_tree_flag, ACC_UPDATE_DEVICE(Nextnode [0:NumPart])));
#ifdef LT_STELLAREVOLUTION
    ACC_PRAGMA(ACC_UPDATE_DEVICE(SpeciesIdx [0:LT_NMet]));
    ACC_PRAGMA(ACC_UPDATE_DEVICE(SpeciesPos [0:WalCool_n_Ab]));
    ACC_PRAGMA(ACC_UPDATE_DEVICE(CoolZvalue [0:ZBins]));
    ACC_PRAGMA(ACC_UPDATE_DEVICE(SFs [0:SFs_dim], Acc_SFs_PhysDensThresh_table [0:SFs_dim * ZBins]));
#endif // LT_STELLAREVOLUTION

#ifdef PERIODIC
    ACC_PRAGMA(ACC_UPDATE_DEVICE(boxHalf, boxSize, fac_intp, fcorrx, fcorry, fcorrz, potcorr));
    // Nitya - why twice?
    // #pragma acc update device(boxHalf, boxSize, fac_intp, fcorrx, fcorry, fcorrz, potcorr)
#endif // PERIODIC

    ACC_PRAGMA(ACC_UPDATE_DEVICE(Nextnode [All.MaxPart:acc_all.len_nextnode - All.MaxPart]) if (acc_all.no_tree_flag));
    ACC_PRAGMA(ACC_UPDATE_DEVICE(Nodes_base [0:NodesSize]));

    ACC_PRAGMA(ACC_UPDATE_DEVICE(shortrange_table [0:NTAB], shortrange_table_potential [0:NTAB]));
    ACC_PRAGMA(ACC_UPDATE_DEVICE(All, TakeLevel, MaxNodes, Numnodestree, NActivePart, AccErrorCode, NumPart, NodesSize,
                                 N_gas));
#ifdef PERIODIC
#ifdef LONG_X
    ACC_PRAGMA(ACC_UPDATE_DEVICE(boxHalf_X, boxSize_X));
#endif // LONG_X
#ifdef LONG_Y
    ACC_PRAGMA(ACC_UPDATE_DEVICE(boxHalf_Y, boxSize_Y));
#endif // LONG_Y
#ifdef LONG_Z
    ACC_PRAGMA(ACC_UPDATE_DEVICE(boxHalf_Z, boxSize_Z));
#endif // LONG_Z

#endif
    VERBOSE(2, "Copied data to GPU region");

    /*save pointers*/
    if (acc_all.no_tree_flag)
    {
        acc_all.active_particle_list_pointer = ActiveParticleList;
        acc_all.walklitep_pointer = WalkLiteP;
        acc_all.nodes_base_pointer = Nodes_base;
        acc_all.nextnode_pointer = Nextnode;
        acc_all.extnodes_base_pointer = Extnodes_base;

#ifdef LT_STELLAREVOLUTION
        acc_all.SpeciesIdx_pointer = SpeciesIdx;
        acc_all.SpeciesPos_pointer = SpeciesPos;
        acc_all.SFs_pointer = (SF_Type *)SFs; // boh ma viene fatto in vari luoghi
        acc_all.CoolZvalue_pointer = CoolZvalue;
        acc_all.Acc_SFs_PDT_pointer = Acc_SFs_PhysDensThresh_table;
#endif // LT_STELLAREVOLUTION
    }
    acc_all.no_tree_flag = 0;
    acc_all.inside_data_region = 1;
    acc_all.wrong_next_node_flag = 0;

    VERBOSE(3, "Set pointer");
}

/**
 * @brief Safely exits the GPU region and updates relevant OpenACC structures.
 *
 * This function handles the proper exit from a GPU computation region, checking
 * and updating OpenACC structures, ensuring consistency between the CPU and GPU.
 * It verifies if key pointers have changed or if the tree needs to be rebuilt,
 * and sets flags accordingly. Additionally, it performs cleanup by deleting
 * OpenACC-managed structures and resetting tracking variables.
 *
 * @note This function also checks if the implementation is compatible with
 * restart scenarios or cases involving changes to runtime structures like `Nextnode`.
 */
void update_openacc_structures_exit(void)
{
    VERBOSE(3, "=============>Exiting from GPU region NumPart=%d", NumPart);

    NodesSize = Numnodestree;
    VERBOSE(3, "inside data region? %d", acc_all.inside_data_region);
    if (acc_all.no_tree_flag < 0 || acc_all.len_nodes_base < 0)
    {
        ENDRUN("Lenght of the Tree is not set. I Never tested the code with restart. \n Probably viriables Acc* must "
               "be set in restart.c if the tree is not rebuilt on runtime. notreeflag = %d, len_nodes_base=%d",
               acc_all.no_tree_flag, acc_all.len_nodes_base);
    }

    if (Nodes_base != acc_all.nodes_base_pointer || Nextnode != acc_all.nextnode_pointer ||
        Extnodes_base != acc_all.extnodes_base_pointer || ActiveParticleList != acc_all.active_particle_list_pointer)
        acc_all.no_tree_flag = 1;

    if (acc_all.wrong_next_node_flag)
    {
        ENDRUN("OpenACC implementation still not tested with star formation (so with runtime Nextnode changes). In "
               "doubt add if (AccHasWrongNextnode) AccHasNoTree=1; But you will lose performance.");
        acc_all.no_tree_flag = 1;
        // you will lose performance. If AccHasWrongNextnode then you need to send only Nextnode to the GPU. Pay
        // attention that its size changed (there is a new particle.
    }
    if (acc_all.last_numpart != NumPart)
        acc_all.no_tree_flag = 1; // if numpart changed, we reload stuff    acc_all.last_numpart=NumPart;

    VERBOSE(3, "no flag? %d", acc_all.no_tree_flag);

#ifdef ACC_OPENACC

    ACC_PRAGMA(ACC_EXIT(ACC_DELETE(
        acc_all.extnodes_base_pointer, acc_all.nodes_base_pointer, acc_all.nextnode_pointer, acc_all.walklitep_pointer,
        acc_all.active_particle_list_pointer, shortrange_table,
        shortrange_table_potential OTHER_EXIT))); // MH if(acc_all.inside_data_region && acc_all.no_tree_flag)
    /*
#ifdef PERIODIC
#ifdef LONG_Z
    ACC_PRAGMA(ACC_EXIT(ACC_DELETE(boxHalf_Z, boxSize_Z)));
#endif // LONG_Z
#ifdef LONG_Y
    ACC_PRAGMA(ACC_EXIT(ACC_DELETE(boxHalf_Y, boxSize_Y)));
#endif // LONG_Y
#ifdef LONG_X
    ACC_PRAGMA(ACC_EXIT(ACC_DELETE(boxHalf_X, boxSize_X)));
#endif // LONG_X
    ACC_PRAGMA(ACC_EXIT(ACC_DELETE(boxHalf, boxSize, fac_intp, fcorrx, fcorry, fcorrz, potcorr)));
#endif
    */
#elif defined(ACC_OPENMP)
    ACC_PRAGMA(ACC_EXIT(ACC_DELETE(Extnodes_base [0:acc_all.len_nodes_base], Nodes_base [0:acc_all.len_nodes_base],
                                   Nextnode [0:acc_all.len_nextnode] OTHER_EXIT)));
#endif // ACC_OPENACC

    acc_all.inside_data_region = 0;
    acc_all.entered_gpu = 0;
    VERBOSE(3, "Exited from GPU region");
}

/**
 * @brief Update the properties of WalkLiteP particles based on P particles.
 *
 * This function updates the position, type, smoothing length, mass, and old acceleration
 * of each WalkLiteP particle from the corresponding properties of P particles.
 *
 * @note Assumes P and WalkLiteP arrays are already allocated and have compatible structures.
 */
void update_walk_lite_p(void)
{
#pragma omp parallel for
    for (int i = 0; i < NumPart; i++)
    {
        WalkLiteP[i].Pos[0] = P[i].Pos[0];
        WalkLiteP[i].Pos[1] = P[i].Pos[1];
        WalkLiteP[i].Pos[2] = P[i].Pos[2];
        WalkLiteP[i].Type = P[i].Type;
        WalkLiteP[i].Hsml = P[i].Hsml;
        WalkLiteP[i].Mass = P[i].Mass;
        WalkLiteP[i].OldAcc = P[i].OldAcc;
        WalkLiteP[i].TimeBin = P[i].TimeBin;
#ifdef ACC_ID
        WalkLiteP[i].ID = P[i].ID;
#endif // ACC_ID
    }

#ifdef ACC_OPENMP
    acc_all.update_walklitep = 1;
#endif // ACC_OPENMP
}

#ifdef ACC_OPENMP
// Nitya - I want to be able to delete data only when I need to do so.
// Extracting this to keep the main codebase clean of OpenMP offload pragmas
void update_openacc_walklite_exit(void)
{

    ACC_PRAGMA(ACC_EXIT(ACC_DELETE(
        WalkLiteP [0:GpuWalkLitePAlloc]))); // Deleting on CPU before GPU is causing an issue with the pointer mapping
}

void update_openacc_APL_exit(void)
{

    ACC_PRAGMA(ACC_EXIT(
        ACC_DELETE(ActiveParticleList
                   [0:GpuAPLAlloc]))); // Deleting on CPU before GPU is causing an issue with the pointer mapping
}
#endif // ACC_OPENMP
