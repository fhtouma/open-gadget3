#ifdef ACC_OPENACC
#include <openacc.h>
#elif defined(ACC_OPENMP)
#include <omp.h>
#endif

#pragma acc routine
int ngb_treefind_pairs_threads_local(MyLongDouble *searchcenter, MyFloat hsml, int mode, int *startnode,
                                     struct gravity_walkdata *aP, int *ngblist, int maxnumngb, int i_node);

#pragma acc routine
int hydro_evaluate_local(int active_target, int p_target, int mode, int *ngblist, int numngb,
                         struct hydrodata_in *HydroDataGet, struct hydrodata_out *HydroDataResult,
                         struct gravity_walkdata *P, struct hydrodata_in *, int i_node, int node);

#pragma acc routine
void hydra_evaluate_shockfinder_openacc(struct hydrodata_in *local, struct hydrodata_out *out,
                                        struct kernel_hydra *kernel, int j, struct gravity_walkdata *P,
                                        struct hydrodata_in *SphP);

inline int openacc_hydra_init(int &should_drift, int &DoPrimaryOnGPU, int *&HydraActiveParticleList,
                              struct hydrodata_out *&LiteHOut, struct hydrodata_in *&LiteHIn)
{

    int NHydraActivePart = 0;

    ENDRUN_IF((acc_all.go_gpu != 0 && acc_all.go_gpu != 1), "acc_all.go_gpu should be 0 or 1 ", acc_all.go_gpu);

    DoPrimaryOnGPU = acc_all.go_gpu;
    should_drift = !acc_all.go_gpu;

    LiteHIn = (struct hydrodata_in *)mymalloc("LiteDI", N_gas * sizeof(struct hydrodata_in));

    if (DoPrimaryOnGPU)
    {
#pragma omp parallel for
        for (int i = 0; i < N_gas; i++)
        {
            // WalkLiteP[i].Hsml = P[i].Hsml;
            // WalkLiteP[i].TimeBin = P[i].TimeBin;
#ifdef BLACK_HOLES
            if (P[i].Type == 0 && P[i].Mass > 0)
#else
            if (P[i].Type == 0)
#endif
                particle2in_hydra(&LiteHIn[i], i);
        }
    }
    HydraActiveParticleList = (int *)mymalloc("DAPL", NActivePart * sizeof(int));

    NHydraActivePart = 0;
    if (DoPrimaryOnGPU)
    {
#pragma omp parallel for
        for (int il = 0; il < NActivePart; il++)
        {
            int i = ActiveParticleList[il];
#ifdef BLACK_HOLES
            if (P[i].Type == 0 && P[i].Mass > 0)
#else
            if (P[i].Type == 0)
#endif
            {
                int iHydraActivePart;
#pragma omp atomic capture
                iHydraActivePart = NHydraActivePart++;
                HydraActiveParticleList[iHydraActivePart] = i;
            }
        }

        if (DoPrimaryOnGPU)
            DoPrimaryOnGPU = NHydraActivePart > ACC_ACTIVEPART_CPU;
    }
    if (DoPrimaryOnGPU) // we need this re-update because between density and hydro we update hmax between nodes
    {
        // update_walk_lite_p();
        // update_openacc_structures();
        ACC_PRAGMA(ACC_UPDATE_DEVICE(Nodes_base [0:NodesSize]));
    }
    if (DoPrimaryOnGPU)
    {
        struct hydrodata_out out;
        memset((unsigned char *)&out, 0, sizeof(struct hydrodata_out));
#pragma omp parallel for
        for (int il = 0; il < NHydraActivePart; il++)
        {
            int i = HydraActiveParticleList[il];
#ifdef AR_FIX_ASSIGN
            P[i].assigned = 0;
#endif
            // ProcessedFlag[i]=0;
            out2particle_hydra(&out, i, 0);
        }
    }
    LiteHOut = (struct hydrodata_out *)mymalloc("LiteHO", NHydraActivePart * sizeof(struct hydrodata_out));
    return NHydraActivePart;
}

inline void openacc_hydra_primary_phase(int DoPrimaryOnGPU, int NHydraActivePart, int *HydraActiveParticleList,
                                        struct hydrodata_out *LiteHOut, hydrodata_in *LiteHIn)
{

    if (DoPrimaryOnGPU && NHydraActivePart > 0)
    {
        VERBOSE(3, "Hydra on GPU");

        // #pragma acc update device(
        //

#if defined(ACC_OPENACC)
        int MiniNGBList[ACC_GPU_NGB];
#pragma acc parallel loop present(WalkLiteP [0:N_gas],                                                                 \
                                  LiteHOut [0:NHydraActivePart]) private(MiniNGBList) if (DoPrimaryOnGPU) async(1)
#elif defined(ACC_NOACC)
#pragma omp parallel for
#endif
        for (int i = 0; i < NHydraActivePart; i++)
        {

#ifdef ACC_NOACC
            int MiniNGBList[ACC_GPU_NGB];
#endif

            int p_target = HydraActiveParticleList[i];
            int startnode = All.MaxPart;
            int endnode = startnode;
            int i_node = 0;
            while (endnode >= 0)
            {
                startnode = endnode;
                int numngb = ngb_treefind_pairs_threads_local(WalkLiteP[p_target].Pos, WalkLiteP[p_target].Hsml, 2,
                                                              &endnode, WalkLiteP, MiniNGBList, ACC_GPU_NGB, i_node);
                hydro_evaluate_local(i, p_target, 2, MiniNGBList, numngb, NULL, LiteHOut, WalkLiteP, LiteHIn, i_node,
                                     startnode);

                i_node++;
            }
        } // end parallel for
    } // end do primary on gpu
}

inline void openacc_hydra_secondary_phase(struct hydrodata_in *HydroDataGet, struct hydrodata_out *HydroDataResult,
                                          struct hydrodata_in *LiteHIn, int DoPrimaryOnGPU, int should_drift)
{

    int DoSecondaryOnGPU = DoPrimaryOnGPU && (Nimport > ACC_ACTIVEPART_II_CPU); // && acc_async_test(1);
#ifdef ACC_II_TEST
    DoSecondaryOnGPU = DoSecondaryOnGPU && acc_async_test(1);
#endif

    if (!DoSecondaryOnGPU)
    {
        VERBOSE(1, " ar_hydro_evaluate_sekondary(%d)m Nimport=%d loop on CPU", !acc_all.go_gpu, Nimport);
#pragma omp parallel
        {
            int mainthreadid = ThisThread;
            ar_green_evaluate_secondary(HydroDataGet, hydro_evaluate, Module_Hydro, TreeWalkType_GreenTreeWalk,
                                        NeighbourSearchCriteria_Hydro, &ThisThread, should_drift);
        }
    }
    else if (Nimport > 0)
    { // do secondary on GPU

        int MiniNGBListII[ACC_GPU_NGB];
#ifndef ACC_II_TEST
#pragma acc wait(1)
#endif
        TIMER_PUSH(1, "ACC_II");
#pragma acc parallel loop copyin(HydroDataGet [0:Nimport], DataNodeListGet [0:Nimport]) present(LiteHIn [0:N_gas])     \
    copyout(HydroDataResult [0:Nimport]) private(MiniNGBListII) if (DoPrimaryOnGPU)
        for (int i = 0; i < Nimport; i++)
        {

            int node_list_i = 0;
            int i_node = 0;
            for (int node_list_i = 0; node_list_i < NODELISTLENGTH; node_list_i++)
            {
                if (DataNodeListGet[i].NodeList[node_list_i] == -1)
                    break;
                int startnode = DataNodeListGet[i].NodeList[node_list_i];

                int endnode = startnode;
                int first_iter = 1;
                while (endnode >= 0)
                {
                    startnode = endnode;

                    int numngb =
                        ngb_treefind_pairs_threads_local(HydroDataGet[i].Pos, HydroDataGet[i].Hsml, 1, &endnode,
                                                         WalkLiteP, MiniNGBListII, ACC_GPU_NGB, first_iter);
                    hydro_evaluate_local(i, i, 1, MiniNGBListII, numngb, HydroDataGet, HydroDataResult, WalkLiteP,
                                         LiteHIn, i_node,
                                         startnode); // 0;

                    i_node++;
                    first_iter = 0;
                    //  break;
                } // end for nodes
            }
        }
        TIMER_POP(1, "ACC_II");
    }
}
