/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief perform MFM flux calculation.
 *
 * This file contains the core of the MFM flux calculation.
 * Compute Godunov fluxes for all active particles on this step and convert them
 * to changes in hydrodynamical quantities.
 *
 * @author GADGET-development team, led by Volker Springel and Klaus Dolag.
 *
 * @copyright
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
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.  IN NO EVENT SHALL
 * THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
 * FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
 * DEALINGS IN THE SOFTWARE.
 */
#include "../CodeBase/allvars.hpp"
#include "../CodeBase/proto.hpp"
#include "../System/communication.hpp"
#include "../Hydro/kernel.hpp"
#include <gsl/gsl_math.h>
#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "Matrix.hpp"
#include "mfm.hpp"

#ifndef ACC_INCLUDE_HYDRA
#include "../Hydro/hydra_structs.hpp"
#if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
struct hydro_store_out_mfm *HydroStoreOutMfm;
#endif // defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
#ifdef AR_FIX_TIME_DEP_ART_COND
struct hydro_store_out *HydroStoreOut;
#endif // AR_FIX_TIME_DEP_ART_COND
struct fluxdata_in *FluxDataIn, *FluxDataGet;
struct fluxdata_out *FluxDataResult, *FluxDataOut;
#endif // ACC_INCLUDE_HYDRA
#include "mfm_fluxes.hpp"
#include "../Hydro/hydra_extra.hpp"

#ifdef SHOCKFINDER
#include "../Hydro/shockfinder.hpp"
#endif // SHOCKFINDER

#include "../CodeBase/greentree.hpp"

static MyAtLeastDouble hubble_a, atime, hubble_a2, fac_mu, fac_vsic_fix, a3inv;

#include "../Hydro/hydra.hpp"

/*! Create reduced particle data structure for communicating to other nodes for gradient computation */
#define particle2in_flux particle2in_hydra

/*! Create data structure with partial sums/results to send back to particle host node */
#define out2particle_flux out2particle_hydra

/**
 * @brief Compute MFM Fluxes.
 *
 * This function is the driver routine for the calculation of hydrodynamical
 * force and rate of change of internal energy / entropy for all active
 * particles if the MFM solver is used.
 */
void mfm_fluxes(void)
{
    TIMER_PUSH(2, "Initializing");

#if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
    HydroStoreOutMfm = (hydro_store_out_mfm *)mymalloc("HydroStoreOutMfm", NumPart * sizeof(hydro_store_out_mfm));
#endif // defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
#ifdef AR_FIX_TIME_DEP_ART_COND
    HydroStoreOut = (hydro_store_out *)mymalloc("HydroStoreOut", NumPart * sizeof(hydro_store_out));
#endif // AR_FIX_TIME_DEP_ART_COND

    if (All.ComovingIntegrationOn)
    {
        /* Factors for comoving integration of hydro */
        hubble_a = hubble_function(All.Time);
        hubble_a2 = All.Time * All.Time * hubble_a;

        fac_mu = pow(All.Time, 3 * (GAMMA - 1) / 2) / All.Time;
        fac_vsic_fix = hubble_a * pow(All.Time, 3 * GAMMA_MINUS1);

        a3inv = 1 / (All.Time * All.Time * All.Time);
        atime = All.Time;
    }
    else
    {
        hubble_a = hubble_a2 = atime = fac_mu = fac_vsic_fix = a3inv = 1.0;
    }

    int NTaskTimesNumPart = ((int)(maxThreads)) * ((int)(NumPart / DENSITY_LESS_NGB_FACTOR));
    Ngblist = (int *)mymalloc("Ngblist", NTaskTimesNumPart * sizeof(int));
    RecyclingBuffer = (int *)mymalloc("RecyclingBuffer;", NTaskTimesNumPart * sizeof(int));

    TIMER_PUSH(1, "MFMFLUX_ZEROING");
#if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
#ifdef _OPENMP
#pragma omp parallel for
    for (int il = 0; il < NActivePart; il++)
    {
        int i = ActiveParticleList[il];
#else // _OPENMP
    for (int i = FirstActiveParticle; i >= 0; i = NextActiveParticle[i])
    {
#endif // _OPENMP
        if (flux_isactive(i))
        {
            for (int k = 0; k < 3; k++)
            {
                HydroStoreOutMfm[i].gradPhi[k] = 0.0;
                HydroStoreOutMfm[i].gradPhi_dB[k] = 0.0;
            }
        }
    } // for ActiveParticleList
#endif // defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
    TIMER_POP(1, "MFMFLUX_ZEROING");
    TIMER_POP(2, "Initializing");

    /* allocate buffers to arrange communication */
    size_t MyBufferSize = KD_BUFFER_MANAGEMENT * FreeBytes / (1024.0 * 1024.0);

    All.BunchSize =
        (int)((MyBufferSize * 1024 * 1024) /
              (sizeof(struct data_index) + sizeof(struct data_nodelist) + sizeof(struct fluxdata_in) +
               sizeof(struct fluxdata_out) + sizemax(sizeof(struct fluxdata_in), sizeof(struct fluxdata_out))));
    DataIndexTable = (struct data_index *)mymalloc("DataIndexTable", All.BunchSize * sizeof(struct data_index));
    DataNodeList = (struct data_nodelist *)mymalloc("DataNodeList", All.BunchSize * sizeof(struct data_nodelist));

    VERBOSE(2, "MFM fluxes: using %g MB for buffering, %g MB remaining for other buffers", MyBufferSize / 1.0,
            FreeBytes / (1024.0 * 1024.0));

    // begin with this index
    NextParticle = FirstActiveParticle;

    int ndone, group_particles = 1;

    int DoPrimaryOnGPU = 0;
    int should_drift = 1;
    do
    {
        BufferFullFlag = 0;
        Nexport = 0;
        int save_NextParticle = NextParticle;

        for (int j = 0; j < NTask; j++)
        {
            Exportflag[j] = -1;
        }

        TIMER_PUSH(2, "Primary");
        TIMER_PUSH(1, "MFMFLUX_COMPUTE");

#ifdef _OPENMP
#pragma omp parallel
#endif // _OPENMP
        ar_green_evaluate_primary(
            flux_isactive, flux_evaluate, Module_MfmFluxes,
#if defined(CS_MODEL) && defined(CS_DECOUPLING)
            TreeWalkType_Gadget3TreeWalk,
#else // defined(CS_MODEL) && defined(CS_DECOUPLING)
            TreeWalkType_GreenTreeWalk,
#endif // defined(CS_MODEL) && defined(CS_DECOUPLING)
            NextParticleLoop_ActiveParticleList, NeighbourSearchCriteria_Density,
#if defined(CS_MODEL) && defined(CS_DECOUPLING)
            cs_group_criteria<particle_data *>, // actually not called as TreeWalkType_Gadget3TreeWalk is used
            cs_treewalk_filter_pairs_decoupling_criteria_IPhase<particle_data *>,
#endif // CS_MODEL && CS_DECOUPLING
            &ThisThread, DoPrimaryOnGPU, should_drift, group_particles, ProcessedFlag_mfm_fluxes);

        TIMER_POP(1, "MFMFLUX_COMPUTE");
        TIMER_POPPUSH(2, "Primary", "Exchange");
        TIMER_PUSH(1, "MFMFLUX_PREPARE");

        /* if we are not grouping particles and SendRecv fails, then we panic as there is no memory to process even a
         * single particles */
        int panic_on_error = !group_particles;
        int is_send_receive_ok =
            prepare_sendrec_offset_send(save_NextParticle, panic_on_error); // 1 means panic on bufer too small

        TIMER_POP(1, "MFMFLUX_PREPARE");

        if (!is_send_receive_ok)
        {
            TIMER_POPPUSH(2, "Exchange", "Primary");
            group_particles = 0;
            continue;
        }

        TIMER_PUSH(1, "MFMFLUX_COPY_IN");

        FluxDataGet = (struct fluxdata_in *)mymalloc("FluxDataGet", Nimport * sizeof(struct fluxdata_in));
        DataNodeListGet = (struct data_nodelist *)mymalloc("DataNodeListGet", Nimport * sizeof(struct data_nodelist));
        FluxDataIn = (struct fluxdata_in *)mymalloc("FluxDataIn", Nexport * sizeof(struct fluxdata_in));
        DataNodeListIn = (struct data_nodelist *)mymalloc("DataNodeListIn", Nexport * sizeof(struct data_nodelist));
        fluxdata_in FluxDataIn_zero{};
        for (int j = 0; j < Nexport; ++j)
        {
            memcpy(&FluxDataIn[j], &FluxDataIn_zero, sizeof(fluxdata_in));
        }

        /* prepare particle data for export */
        for (int j = 0; j < Nexport; j++)
        {
            int place = DataIndexTable[j].Index;
            particle2in_flux(&FluxDataIn[j], place);
        }

        copy_data_nodelist();

        // exchange particle data
        TIMER_POPPUSH(1, "MFMFLUX_COPY_IN", "MFMFLUX_COMM");
        templated_exchange_data_in_get(FluxDataIn, FluxDataGet, 1, TAG_FLUX_A);
        TIMER_POP(1, "MFMFLUX_COMM");

        TIMER_POPPUSH(2, "Exchange", "Secondary");

        TIMER_PUSH(1, "MFMFLUX_ZERO_AND_COPY");
        myfree(DataNodeListIn);
        myfree(FluxDataIn);
        FluxDataResult = (struct fluxdata_out *)mymalloc("FluxDataResult", Nimport * sizeof(struct fluxdata_out));
        FluxDataOut = (struct fluxdata_out *)mymalloc("FluxDataOut", Nexport * sizeof(struct fluxdata_out));
        fluxdata_out FluxDataOut_zero{};
        for (int j = 0; j < Nimport; ++j)
        {
            memcpy(&FluxDataResult[j], &FluxDataOut_zero, sizeof(fluxdata_out));
        }

        report_memory_usage(&HighMark_mfmflux, "MFM_FLUXES");
        TIMER_POPPUSH(1, "MFMFLUX_ZERO_AND_COPY", "MFMFLUX_COMPUTE");

        // now do the particles that were sent to us
        NextJ = 0;

#ifdef _OPENMP
#pragma omp parallel
#endif // _OPENMP
        ar_green_evaluate_secondary(
            FluxDataGet, flux_evaluate, Module_MfmFluxes,
#if defined(CS_MODEL) && defined(CS_DECOUPLING)
            TreeWalkType_Gadget3TreeWalk,
#else // defined(CS_MODEL) && defined(CS_DECOUPLING)
            TreeWalkType_GreenTreeWalk,
#endif // defined(CS_MODEL) && defined(CS_DECOUPLING)
            NeighbourSearchCriteria_Density,
#if defined(CS_MODEL) && defined(CS_DECOUPLING)
            cs_group_criteria<hydrodata_in *>, // actually not called as TreeWalkType_Gadget3TreeWalk is used
            cs_treewalk_filter_pairs_decoupling_criteria_IIPhase<hydrodata_in *>,
#endif // defined(CS_MODEL) && defined(CS_DECOUPLING)
            &ThisThread, should_drift);

        TIMER_POPPUSH(1, "MFMFLUX_COMPUTE", "MFMFLUX_WAIT");

        int ndone_flag;
        if (NextParticle < 0)
        {
            ndone_flag = 1;
        }
        else
        {
            ndone_flag = 0;
        }

        MPI_Allreduce(&ndone_flag, &ndone, 1, MPI_INT, MPI_SUM, MYMPI_COMM_WORLD);
        TIMER_POPPUSH(1, "MFMFLUX_WAIT", "MFMFLUX_COMM");
        TIMER_POPPUSH(2, "Secondary", "Send_Results");
        templated_exchange_data_Sendrecv(FluxDataResult, FluxDataOut, TAG_FLUX_B, Recv_offset, Recv_count, Send_offset,
                                         Send_count);
        TIMER_POPPUSH(1, "MFMFLUX_COMM", "MFMFLUX_COPY");

        // add the result to the local particles
        for (int j = 0; j < Nexport; j++)
        {
            int place = DataIndexTable[j].Index;
            out2particle_flux(&FluxDataOut[j], place, 1, 1);
        }
        TIMER_POP(1, "MFMFLUX_COPY");
        TIMER_POP(2, "Send_Results");

        myfree(FluxDataOut);
        myfree(FluxDataResult);
        myfree(DataNodeListGet);
        myfree(FluxDataGet);
    } while (ndone < NTask);

    myfree(DataNodeList);
    myfree(DataIndexTable);
    myfree(RecyclingBuffer);
    myfree(Ngblist);

    TIMER_PUSH(2, "Final_Operations");
    TIMER_PUSH(1, "MFMFLUX_FINAL");

    // do final operations on results
#ifdef _OPENMP
#pragma omp parallel for
    for (int il = 0; il < NActivePart; il++)
    {
        int i = ActiveParticleList[il];
#else // _OPENMP
    for (int i = FirstActiveParticle; i >= 0; i = NextActiveParticle[i])
    {
#endif // _OPENMP
        if (flux_isactive(i))
        {
            // same functions as in hydra.c

#ifdef AR_FIX_TIME_DEP_ART_COND
            SphP[i].MaxSignalVel = HydroStoreOut[i].MaxSignalVelOut;
#endif // AR_FIX_TIME_DEP_ART_COND

            scale_dt_entropy(i, hubble_a2);

#if defined(AA_ATMOSPHERE_FORCE) && !defined(NOACCEL)
            add_aa_atmosphere_force(i);
#endif // if defined(AA_ATMOSPHERE_FORCE) && !defined(NOACCEL)

#ifdef NAVIERSTOKES
            navierstokes_viscosity_final(i, hubble_a2, a3inv);
#endif // NAVIERSTOKES

#if defined(JD_DPP) && !defined(JD_DPPONSNAPSHOTONLY)
            compute_Dpp(i);
#endif // if defined(JD_DPP) && !defined(JD_DPPONSNAPSHOTONLY)

#ifdef TIME_DEP_ART_COND
#if !defined(NOGRAVITY) && (TIME_DEP_ART_COND > 0)
            eval_art_cond(i);
#endif // !defined(NOGRAVITY) && (TIME_DEP_ART_COND > 0)
#endif // TIME_DEP_ART_COND

#ifdef TIME_DEP_ART_VISC
#if TIME_DEP_ART_VISC == 0
            eval_art_visc(i, fac_mu, hubble_a);
#endif // TIME_DEP_ART_VISC == 0
#endif // TIME_DEP_ART_VISC

#ifdef MAGNETIC
#if defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
            scale_energy_gradient(i);
#endif // if defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
#ifdef AA_OUTPUT_GRADS
            scale_pressure_gradient(i);
#endif // AA_OUTPUT_GRADS

#if defined(TIME_DEP_MAGN_DISP) && ((TIME_DEP_MAGN_DISP == 0) || (TIME_DEP_MAGN_DISP == 0))
            calculate_magn_disp(i, fac_mu);
#endif // defined(TIME_DEP_MAGN_DISP) && ((TIME_DEP_MAGN_DISP==0) || (TIME_DEP_MAGN_DISP==0))

//        lorentz_force_final(i);

// #ifdef DIVBCLEANING_DEDNER
//        perform_dedner_cleaning(i, atime, hubble_a2);
// #endif // DEDNER
#endif // MAGNETIC

#if (defined(SHOCKFINDER) && !defined(READ_MACH))
            // compute Mach number, shock speed and shock compression
            shockfinder_calculate_shock_properties(i);
#endif // SHOCKFINDER

#ifdef LMB_SPECTRAL_CRs
            spectral_crs_shock_injection(i);
#endif // LMB_SPECTRAL_CRs

#ifdef RT_RAD_PRESSURE
            calculate_rad_pressure(i);
#endif // RT_RAD_PRESSURE

            // now comes the MFM specific part
            double dt_entr_phys;
            integertime ti_step, tstart_step, tend_step;
            ti_step = P[i].TimeBin ? (((integertime)1) << P[i].TimeBin) : 0;
            tstart_step = P[i].Ti_begstep; /* start of step */
            tend_step = P[i].Ti_begstep + ti_step; /* end of step */

            dt_entr_phys = units->timestep_to_physical * (tend_step - tstart_step) * All.Timebase_interval;

#ifdef MAGNETIC
#ifndef NO_POWELL_CLEANING
            perform_powell_cleaning(i, dt_entr_phys);
#endif // NO_POWELL_CLEANING

#ifdef DIVBCLEANING_DEDNER
            perform_dedner_cleaning_mfm(i, dt_entr_phys);
#endif // DIVBCLEANING_DEDNER
       // write the MFM value into divB
            SphP[i].divB = sqrt(mu0) * units->bfld_to_comoving * SphP[i].divBMfm;
#endif // MAGNETIC
            convert_total_to_internal_energy_flux(i, dt_entr_phys);
            mfm_fluxes_to_code(i, tstart_step, tend_step);

#ifdef SPH_BND_PARTICLES
            set_bnd_particles(i);
#endif // SPH_BND_PARTICLES

#ifdef WINDS
            do_wind_final(i, fac_mu, a3inv);
#endif // WINDS
        } // if (flux_isactive(i))
    } // for
    TIMER_POP(1, "MFMFLUX_FINAL");
    TIMER_POP(2, "Final_Operations");

#ifdef AR_FIX_TIME_DEP_ART_COND
    myfree(HydroStoreOut);
#endif // AR_FIX_TIME_DEP_ART_COND
#if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
    myfree(HydroStoreOutMfm);
#endif // defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
}

/**
 * @brief Evaluates MFM fluxes for particles in the simulation.
 *
 * This function evaluates MFM fluxes for particles in the simulation, including computation of MFM quantities and
 * interactions with surrounding particles.
 *
 * @param target Index of the target particle for which hydrodynamic properties are evaluated.
 * @param mode Evaluation mode, determining the specific actions taken by the function.
 * @param ngblist List of neighboring particles within the interaction range.
 * @param extended_numngb_inbox Extended number of neighbors in the interaction range.
 * @param i_startnode Starting index of the oct-tree node for the current particle.
 * @param node Index of the oct-tree node containing the target particle.
 * @param i_node Index of the target particle within its oct-tree node.
 * @param data Additional data needed for the computation.
 *
 * @return Returns 0 upon successful completion of the function. Returns -1 if an error occurs during computation.
 */
int flux_evaluate(int target, int mode, int *ngblist, int extended_numngb_inbox, int *i_startnode, int node, int i_node,
                  void *data)
{
#ifdef ACC_INCLUDE_HYDRA
    int target;
    int extended_numngb_inbox = numngb;
#else // ACC_INCLUDE_HYDRA
    int numngb;
#endif // ACC_INCLUDE_HYDRA

    kernel_flux kernel;
    fluxdata_in local{};
    fluxdata_out out{};

    if (mode == 0 || mode == 2 || mode == 3)
    {
        particle2in_flux(&local, target);
    }
    else
    {
        local = FluxDataGet[target];
    }

#ifndef NOMUSCL
    double dt_gravkick, dt_entr;
#endif // NOMUSCL
    double dt_hydrokick, dt_entr_phys;
    integertime ti_step, tstart_step, tend_step;
    ti_step = local.TimeBin ? (((integertime)1) << local.TimeBin) : 0;
    tstart_step = local.Ti_begstep; /* start of step */
    tend_step = local.Ti_begstep + ti_step; /* end of step */

    if (All.ComovingIntegrationOn)
    {
#ifndef NOMUSCL
        dt_gravkick = get_gravkick_factor(tstart_step, tend_step);
        dt_entr = (tend_step - tstart_step) * All.Timebase_interval;
#endif // NOMUSCL
        dt_hydrokick = get_hydrokick_factor(tstart_step, tend_step);
        dt_entr_phys = units->timestep_to_physical * (tend_step - tstart_step) *
                       All.Timebase_interval; // used for fluxes, that are all in physical units.
    }
    else
    {
#ifndef NOMUSCL
        dt_gravkick = dt_entr =
#endif // NOMUSCL
            dt_hydrokick = dt_entr_phys = (tend_step - tstart_step) * All.Timebase_interval;
    }

    struct hydrodata_additional additional_variables;
    set_additional_variables_and_kernel_i(&local, &out, atime, &additional_variables, &kernel);

    int startnode = node;
    if (i_node > 0)
    {
        out = FluxDataResult[target];
    }

    while (startnode >= 0)
    {
        while (startnode >= 0)
        {
            if (extended_numngb_inbox == -1)
            {
                return -1;
            }
            numngb = extended_numngb_inbox;
#ifndef ACC_INCLUDE_HYDRA
            startnode = *i_startnode;
            ENDRUN_IF(
                numngb > NumPart / DENSITY_LESS_NGB_FACTOR,
                "hydra: Number of neighbours found (%d) exceeds allowed number (%d) derived from "
                "NumPart/DENSITY_LESS_NGB_FACTOR, to continue, decreas DENSITY_LESS_NGB_FACTOR (currently %f, min "
                "possible val would be 1) !!\n",
                numngb, (int)(NumPart / DENSITY_LESS_NGB_FACTOR), DENSITY_LESS_NGB_FACTOR);
#else // ACC_INCLUDE_HYDRA
            startnode = -1;
#endif // ACC_INCLUDE_HYDRA

#ifdef ACC_HYDRA
            if (mode == 3)
            {
                return numngb;
            }
#endif // ACC_HYDRA
            if (numngb < 0)
            {
                return -1;
            }

            for (int n = 0; n < numngb; n++)
            {
                int j = ngblist[n];

#ifdef BLACK_HOLES
                if (P[j].Mass == 0)
                {
                    continue;
                }
#endif // BLACK_HOLES
#ifdef FG_REMOVE_BND
                if (P[j].ID == 0)
                {
                    continue;
                }
#endif // FG_REMOVE_BND

                set_kernel_distances_ij(&local, j, &kernel);

                // Try to avoid self-interaction terms
                if (kernel.r2 < 1.0e-8 * kernel.h_i * kernel.h_i || kernel.r2 < 1.0e-8 * kernel.h_j * kernel.h_j)
                {
                    continue;
                }

                if (kernel.r2 < kernel.h_i * kernel.h_i || kernel.r2 < kernel.h_j * kernel.h_j)
                {
                    kernel.r = sqrt(kernel.r2);
                    if (kernel.r <= 0)
                    {
                        continue;
                    }

                    set_additional_variables_and_kernel_ij(&local, j, hubble_a2, &additional_variables, &kernel);

                    // same functions as in hydra.c
#if defined(SHOCKFINDER) && !defined(READ_MACH)
#ifdef ACC_INCLUDE_HYDRA
                    shockfinder_calculate_up_and_downstream_quantities_openacc(&local, &out, &kernel, j, P, SphP);
#else // ACC_INCLUDE_HYDRA
                    shockfinder_calculate_up_and_downstream_quantities(&local, &out, &kernel, j);
#endif // ACC_INCLUDE_HYDRA
#endif // if defined(SHOCKFINDER) && !defined(READ_MACH)

#if defined(LMB_SPECTRAL_CRs_SN_SEEDING) || defined(DK_SPECTRAL_SN_SEEDING)
#ifdef ACC_INCLUDE_HYDRA
                    distribute_cr_sn_energy_openacc_openacc(&local, &out, &kernel, j, P, SphP);
#else // ACC_INCLUDE_HYDRA
                    distribute_cr_sn_energy(&local, &out, &kernel, j);
#endif // ACC_INCLUDE_HYDRA
#endif // defined(LMB_SPECTRAL_CRs_SN_SEEDING) || defined(DK_SPECTRAL_SN_SEEDING)

#ifdef MAGNETIC
#ifdef WINDS
#ifdef ACC_INCLUDE_HYDRA
                    do_magnetic_wind_openacc(&local, &kernel, j, P, SphP, &out);
#else // ACC_INCLUDE_HYDRA
                    do_magnetic_wind(&local, &kernel, j, &out);
#endif // ACC_INCLUDE_HYDRA
#endif // WINDS

#ifdef MAGNETIC_SN_SEEDING
#ifdef ACC_INCLUDE_HYDRA
                    do_magnetic_sn_seeding_openacc(&local, &kernel, j, &additional_variables, P, SphP, &out);
#else // ACC_INCLUDE_HYDRA
                    do_magnetic_sn_seeding(&local, &kernel, j, &additional_variables, &out);
#endif // ACC_INCLUDE_HYDRA
#endif // MAGNETIC_SN_SEEDING

// #ifdef ACC_INCLUDE_HYDRA // SPH like terms, not for MFM
//                do_magnetic_induction_openacc(&local, &kernel, j, P, SphP, &out);
// #else // ACC_INCLUDE_HYDRA
//                do_magnetic_induction(&local, &kernel, j, &out);
// #endif // ACC_INCLUDE_HYDRA

// #ifdef DIVBCLEANING_DEDNER
// #ifdef ACC_INCLUDE_HYDRA
//                dedner_calculate_gradphi_openacc(&local, &kernel, j, atime, P, SphP, &out);
// #else // ACC_INCLUDE_HYDRA
//                dedner_calculate_gradphi(&local, &kernel, j, atime, &out);
// #endif // ACC_INCLUDE_HYDRA
// #endif // DIVBCLEANING_DEDNER

// #ifndef NOMAGFORCE // this is the SPH like force, so not present for MFM
// #ifdef ACC_INCLUDE_HYDRA
//                lorentz_force_openacc(&local, &kernel, j, &additional_variables, P, SphP, &out);
// #else // ACC_INCLUDE_HYDRA
//                lorentz_force(&local, &kernel, j, &additional_variables, &out);
// #endif // ACC_INCLUDE_HYDRA

// #endif // NOMAGFORCE
#endif // MAGNETIC

#ifdef ACC_INCLUDE_HYDRA
                    calculate_vsig_openacc(&local, &kernel, j, &additional_variables, P, SphP, &out);
#else // ACC_INCLUDE_HYDRA
                    calculate_vsig(&local, &kernel, j, &additional_variables, &out);
#endif // ACC_INCLUDE_HYDRA

#ifdef ACC_INCLUDE_HYDRA
                    calculate_art_visc_and_ahydro_openacc(&local, &kernel, j, &additional_variables, fac_mu,
                                                          fac_vsic_fix, P, SphP, &out);
#else // ACC_INCLUDE_HYDRA
                    calculate_art_visc_and_ahydro(&local, &kernel, j, &additional_variables, fac_mu, fac_vsic_fix,
                                                  &out);
#endif // ACC_INCLUDE_HYDRA

#ifdef NAVIERSTOKES
#ifdef ACC_INCLUDE_HYDRA
                    navierstokes_viscosity_evaluate_openacc(&local, &kernel, j, a3inv, P, SphP, &out);
#else // ACC_INCLUDE_HYDRA
                    navierstokes_viscosity_evaluate(&local, &kernel, j, a3inv, &out);
#endif // ACC_INCLUDE_HYDRA
#endif // NAVIERSTOKES

#ifdef ARTIFICIAL_CONDUCTIVITY
#ifdef ACC_INCLUDE_HYDRA
                    artificial_conductivity_evaluate_openacc(&local, &kernel, j, P, SphP, &out);
#else // ACC_INCLUDE_HYDRA
                    artificial_conductivity_evaluate(&local, &kernel, j, &out);
#endif // ACC_INCLUDE_HYDRA
#endif // ARTIFICIAL_CONDUCTIVITY

#ifdef LMB_SPECTRAL_CRs_ARTIFICIAL_CONDUCTIVITY
#ifdef ACC_INCLUDE_HYDRA
                    cr_artificial_conductivity_evaluate_openacc(&local, &kernel, j, P, SphP, &out);
#else // ACC_INCLUDE_HYDRA
                    cr_artificial_conductivity_evaluate(&local, &kernel, j, &out);
#endif // ACC_INCLUDE_HYDRA
#endif // LMB_SPECTRAL_CRs_ARTIFICIAL_CONDUCTIVITY

#ifdef MAGNETIC
#ifdef MAGNETIC_DIFFUSION
#ifdef ACC_INCLUDE_HYDRA
                    calculate_magnetic_diffusion_openacc(&local, &kernel, j, P, SphP, &out);
#else // ACC_INCLUDE_HYDRA
                    calculate_magnetic_diffusion(&local, &kernel, j, &out);
#endif // ACC_INCLUDE_HYDRA
#endif // MAGNETIC_DIFFUSION
#ifdef ARTIFICIAL_MAGNETIC_DISSIPATION
#ifdef ACC_INCLUDE_HYDRA
                    calculate_magnetic_dissipation_openacc(&local, &kernel, j, &additional_variables, P, SphP, &out);
#else // ACC_INCLUDE_HYDRA
                    calculate_magnetic_dissipation(&local, &kernel, j, &additional_variables, &out);
#endif // ACC_INCLUDE_HYDRA
#endif // ARTIFICIAL_MAGNETIC_DISSIPATION
#endif // MAGNETIC

                    if (WAKEUP > 0)
                    {
#ifndef GM_MV_MUPPI_NOWU
#ifdef WINDS
                        if (kernel.vsig > WAKEUP * SphP[j].MaxSignalVel && SphP[j].DelayTime <= 0 &&
                            local.DelayTime <= 0)
#else // WINDS
                        if (kernel.vsig > WAKEUP * SphP[j].MaxSignalVel)
#endif // WINDS
#else // GM_MV_MUPPI_NOWU
                        /* GM: NO WAKEUP FROM/TO MULTIPHASE PARTICLES
                                 note: I turn WU off for not-conducing particles */
                        if ((kernel.vsig > WAKEUP * SphP[j].MaxSignalVel) && (SphP[j].MultiPhase == 0) &&
                            (local.MultiPhase == 0) && (local.Noartcond == 0) && (SphP[j].NoArtCond == 0))
#endif // GM_MV_MUPPI_NOWU
                        {
                            if (SPHP(j, wakeup) > local.TimeBin + 1 && P[j].TimeBin > local.TimeBin + 1)
#if defined(_OPENMP) && !defined(ACC_INCLUDE_HYDRA)
#pragma omp critical(__wakeup__)
#endif // defined(_OPENMP) && !defined(ACC_INCLUDE_HYDRA)
                            {
                                if (SPHP(j, wakeup) > local.TimeBin + 1 && P[j].TimeBin > local.TimeBin + 1)
                                {
                                    SPHP(j, wakeup) = local.TimeBin;
#ifdef ACC_INCLUDE_HYDRA
                                    int n_ToWakeUp;
#pragma acc atomic capture
                                    n_ToWakeUp = N_ToWakeUp++;
                                    ToWakeupList[n_ToWakeUp++] = j;
#else // ACC_INCLUDE_HYDRA
                                    ToWakeupList[N_ToWakeUp++] = j;
#endif // ACC_INCLUDE_HYDRA
                                }
                            }
                        }
                    } // if (WAKEUP > 0)

#if defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)
#ifdef ACC_INCLUDE_HYDRA
                    calculate_energy_and_pressure_gradients_openacc(&local, &kernel, j, P, SphP, a3inv, &out);
#else // ACC_INCLUDE_HYDRA
                    calculate_energy_and_pressure_gradients(&local, &kernel, j, a3inv, &out);
#endif // ACC_INCLUDE_HYDRA
#endif // if defined(CONDUCTION_INCLUDEMAGNETIC) || defined(AA_OUTPUT_GRADS)

                    // now comes the MFM specific part of the flux calculation
#ifndef DONT_BIN_MFM_FLUXES
                    // Skip neighbours on shorter steps
                    if (P[j].TimeBin < local.TimeBin)
                    {
                        continue;
                    }
                    if ((P[j].TimeBin == local.TimeBin) && (P[j].ID <= local.ID))
                    {
                        continue; // break degeneracy using the ID
                    }
#endif // DONT_BIN_MFM_FLUXES

                    // avoid self-interaction
                    // if (local.ID == P[j].ID) continue;

#ifdef WINDS
                    if (SphP[j].DelayTime > 0) /* decouple wind particles */
                    {
                        continue;
                    }
#endif // WINDS

                    // Skip interaction if both kernel terms are zero
                    // if (kernel.wk_i < 1.0e-10 && kernel.wk_j < 1.0e-10) continue;
                    calculate_face(local, kernel, j, additional_variables);

                    // Skip interaction if both kernel terms are zero
                    if (additional_variables.Amag == 0)
                    {
                        continue;
                    }

                    set_additional_variables_ij_mfm(local, j, additional_variables);
                    // Compute primitive fluid vectors for the left-hand state of the Riemann problem
                    slopeLimiter->limit_slopes(local.gradW, local.AlphaSlope, additional_variables.drFacei,
                                               additional_variables.Wi, additional_variables.gradWi);

                    // Compute primitive fluid vectors for the right-hand state of the Riemann problem
                    slopeLimiter->limit_slopes(SphP[j].gradW, SphP[j].AlphaSlope, additional_variables.drFacej,
                                               additional_variables.Wj, additional_variables.gradWj);

                    pairwiseSlopeLimiter->limit_slopes_pairwise(local, j, additional_variables.Wi,
                                                                additional_variables.Wj, additional_variables.vface);

#ifdef GT_DUST
                    Vector<NUMDIMS> gradWi_dust[numvar], gradWj_dust[numvar];

                    WFluidVector<mfm_numdims> Wi_dust(local.Wprim_dust);
                    slopeLimiter->limit_slopes(local.gradW_dust, local.AlphaSlope_dust, additional_variables.drFacei,
                                               Wi_dust, gradWi_dust);

                    WFluidVector<mfm_numdims> Wj_dust(SphP[j].Wprim_dust);
                    slopeLimiter->limit_slopes(SphP[j].gradW_dust, SphP[j].AlphaSlope_dust,
                                               additional_variables.drFacej, Wj_dust, gradWj_dust);

                    // Pairwise slope limiter still not compatible with GT_DUST
                    // pairwiseSlopeLimiter->limit_slopes_pairwise(local, j, Wi_dust, Wj_dust,
                    // additional_variables.vface);
#endif // GT_DUST
#ifndef NOMUSCL
                    do_muscl_halfstep_interpolation(local, kernel, j, additional_variables);
#endif // NOMUSCL
       //  check that density and pressure are positive
                    additional_variables.Wi.enforce_positivity();
                    additional_variables.Wj.enforce_positivity();

                    units_to_physical(additional_variables);

                    // Calculate Godunov flux using the selected Riemann solver
                    evaluate_godunov_fluxes(local, j, additional_variables, dt_entr_phys, out);
                } // if(kernel.r2 < kernel.h_i * kernel.h_i || kernel.r2 < kernel.h_j * kernel.h_j)

            } // for(int n = 0; n < numngb_inbox; n++)
        } // while(startnode >= 0)
    } // while(startnode >= 0)

    if (mode == 3)
    {
        return 0;
    }

#ifdef ACC_INCLUDE_HYDRA
    target = active_target;
#endif // ACC_INCLUDE_HYDRA
    /* Now collect the result at the right place */
    if (mode == 0 || mode == 2)
    {
#if defined(_OPENMP) && !defined(DONT_BIN_MFM_FLUXES)
        omp_set_lock(&MfmNgbLockList[target]);
#endif // defined(_OPENMP) && !defined(DONT_BIN_MFM_FLUXES)
#ifdef ACC_INCLUDE_HYDRA
        FluxDataResult[target] = out;
#else // ACC_INCLUDE_HYDRA
        out2particle_flux(&out, target, 0, 1);
#endif // ACC_INCLUDE_HYDRA
#if defined(_OPENMP) && !defined(DONT_BIN_MFM_FLUXES)
        omp_unset_lock(&MfmNgbLockList[target]);
#endif // defined(_OPENMP) && !defined(DONT_BIN_MFM_FLUXES)
    }
    else
    {
        FluxDataResult[target] = out;
    }
    return 0;
}
