#include <openacc.h>

#ifdef LT_METAL_COOLING_WAL
#define set_metallicities_gpu(i, Metallicities, grad_to_phys_fact)                                                     \
    {                                                                                                                  \
        double nonHydmass;                                                                                             \
        double mass;                                                                                                   \
        int pos, j, k;                                                                                                 \
        grad_to_phys_fact *= All.UnitDensity_in_cgs * All.HubbleParam * All.HubbleParam;                               \
        mass = P[i].Mass;                                                                                              \
        for (pos = 0, j = 0; j < WalCool_n_Ab; j++, pos++)                                                             \
            if (SpeciesIdx[j] >= 0)                                                                                    \
            {                                                                                                          \
                if (j == myHyd)                                                                                        \
                {                                                                                                      \
                    for (nonHydmass = 0, k = 0; k < LT_NMetP; k++)                                                     \
                    {                                                                                                  \
                        nonHydmass += SphP[i].Metals[k];                                                               \
                    }                                                                                                  \
                    Metallicities[SpeciesPos[j]] =                                                                     \
                        (double)(mass - nonHydmass) / mass * SphP[i].Density * grad_to_phys_fact;                      \
                }                                                                                                      \
                else                                                                                                   \
                {                                                                                                      \
                    Metallicities[SpeciesPos[j]] = (double)SphP[i].Metals[SpeciesIdx[j]] / mass;                       \
                }                                                                                                      \
                if (j == myHel && UseHeNumberRatio)                                                                    \
                {                                                                                                      \
                    double d = grad_to_phys_fact * SphP[i].Density;                                                    \
                    Metallicities[SpeciesPos[j]] = d;                                                                  \
                }                                                                                                      \
            }                                                                                                          \
        Metallicities[HydPos] /= PROTONMASS;                                                                           \
        if (UseHeNumberRatio)                                                                                          \
        {                                                                                                              \
            Metallicities[HelPos] /= (4 * PROTONMASS * Metallicities[HydPos]);                                         \
        }                                                                                                              \
        Metallicities;                                                                                                 \
    }
#endif // LT_METAL_COOLING_WAL

inline int openacc_gradients_iteration_init(int &should_drift, int &DoPrimaryFirstIterationOnGPU, int &DoPrimaryOnGPU,
                                            int *&GradientsActiveParticleList, struct graddata_out *&LiteDOut)
{

    DoPrimaryFirstIterationOnGPU = acc_all.go_gpu;
    should_drift = !acc_all.go_gpu;

    GradientsActiveParticleList = (int *)mymalloc("DAPL", NActivePart * sizeof(int));
    int NGradientsActivePart = 0;

    DoPrimaryOnGPU = DoPrimaryFirstIterationOnGPU;

    if (DoPrimaryOnGPU)
    {
#pragma omp parallel for
        for (int il = 0; il < NActivePart; il++)
        {
            int i = ActiveParticleList[il];
            if (gradients_isactive(i))
            {
                int iGradientsActivePart;
#pragma omp atomic capture
                iGradientsActivePart = NGradientsActivePart++;
                GradientsActiveParticleList[iGradientsActivePart] = i;
            }
        }
    }
    if (DoPrimaryOnGPU)
        DoPrimaryOnGPU = NGradientsActivePart > ACC_ACTIVEPART_CPU;

    if (DoPrimaryOnGPU)
    {
#pragma omp parallel
        {
            struct graddata_out out;
            memset(&out, 0, sizeof(struct graddata_out));
#pragma omp for
            for (int il = 0; il < NGradientsActivePart; il++)
            {
                int i = GradientsActiveParticleList[il];
                out2particle_gradients(&out, i, 0);
            }
        }
        LiteDOut = (struct graddata_out *)mymalloc("LiteDO", NGradientsActivePart * sizeof(struct graddata_out));
        // let's zero all output-data.
    }

    return NGradientsActivePart;
}

#pragma acc routine
int gradients_evaluate_local(int active_target, int p_target, int mode, int *ngblist, int numngb,
                             struct graddata_in *GradDataGet, struct graddata_out *GradDataResult,
                             struct gravity_walkdata *GP, struct graddata_in *P, int i_node, int node);

#pragma acc routine
int ngb_treefind_variable_threads_local(MyLongDouble *searchcenter, MyFloat hsml, int mode, int *startnode,
                                        struct gravity_walkdata *P, int *ngblist, int maxnumngb, int i_node);

void openacc_gradients_first_phase(int DoPrimaryOnGPU, int NGradientsActivePart, int *GradientsActiveParticleList,
                                   struct graddata_out *LiteDOut, struct graddata_in *LiteDIn)
{

    if (DoPrimaryOnGPU && NGradientsActivePart > 0)
    {

#ifndef ACC_NOACC
        int MiniNGBList[ACC_GPU_NGB];
#pragma acc parallel loop present(WalkLiteP [0:NumPart], LiteDOut [0:NGradientsActivePart]) private(MiniNGBList)       \
    async(1) if (DoPrimaryOnGPU)
#else
#pragma omp parallel for
#endif

        for (int i = 0; i < NGradientsActivePart; i++)
        {

#ifdef ACC_NOACC
            int MiniNGBList[ACC_GPU_NGB];
#endif
            int p_target = GradientsActiveParticleList[i];
            int startnode = All.MaxPart;
            int endnode = startnode;
            int i_node = 0;
            while (endnode >= 0)
            {
                startnode = endnode;
                int numngb = ngb_treefind_variable_threads_local(WalkLiteP[p_target].Pos, WalkLiteP[p_target].Hsml, 2,
                                                                 &endnode, WalkLiteP, MiniNGBList, ACC_GPU_NGB, i_node);

                int ret = gradients_evaluate_local(i, p_target, 2, MiniNGBList, numngb, NULL, LiteDOut, WalkLiteP,
                                                   LiteDIn, i_node, startnode);

                // int ret = 0;
                i_node++;
            }
            // mode is 2 because the computation is very ismilar to the second phae (mode==1) where you have
            // datain/dataout structures and the local P array
            //   break;
        } // end parallel for
    }
}

inline void openacc_gradients_secondary_phase(struct graddata_in *GradDataGet, struct graddata_out *GradDataResult,
                                              struct graddata_in *LiteDIn, int DoPrimaryOnGPU, int should_drift)
{

    int DoSecondaryOnGPU =
        DoPrimaryOnGPU && DoPrimaryOnGPU && (Nimport > ACC_ACTIVEPART_II_CPU); // && acc_async_test(1);
#ifdef ACC_II_TEST
    DoSecondaryOnGPU = DoSecondaryOnGPU && acc_async_test(1);
#endif

    if (!DoSecondaryOnGPU)
    {
#pragma omp parallel
        {
            int mainthreadid = ThisThread;

            ar_green_evaluate_secondary(GradDataGet, gradients_evaluate, Module_Gradients, TreeWalkType_GreenTreeWalk,
                                        NeighbourSearchCriteria_Density, &ThisThread, should_drift);
        }
    }
    else if (Nimport > 0)
    {

        int MiniNGBListII[ACC_GPU_NGB];
#ifndef ACC_II_TEST
#pragma acc wait(1)
#endif
#pragma acc parallel loop copyin(GradDataGet [0:Nimport], DataNodeListGet [0:Nimport])                                 \
    present(WalkLiteP [0:NumPart], LiteDIn [0:NumPart]) copyout(GradDataResult [0:Nimport]) private(MiniNGBListII)
        for (int i = 0; i < Nimport; i++)
        {

            int dummy = 55;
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

                    int numngb = ngb_treefind_variable_threads_local(
                        GradDataGet[i].Pos, GradDataGet[i].Hsml, 1, &endnode, WalkLiteP,
                        /* WalkLiteSPH,*/ MiniNGBListII, ACC_GPU_NGB, first_iter);

                    int ret = gradients_evaluate_local(i, i, 1, MiniNGBListII, numngb, GradDataGet, GradDataResult,
                                                       WalkLiteP, LiteDIn, i_node, startnode);

                    i_node++;
                    first_iter = 0;
                } // end while
            } // end for nodes
        } // end parallel for
        VERBOSE(3, " DONE SECOND FASE  1");
    }
}
inline struct graddata_in *openacc_gradients_init(int &should_drift, int &DoPrimaryFirstIterationOnGPU)
{

    TIMER_PUSH(8, "ACC-gradient_init");
    if (acc_all.go_gpu == -1)
    {
        // first iteration starts with a gradients smoothing length finder:
        update_walk_lite_p();

        acc_all.go_gpu = 1;
        // next time we will run or not on GPU depending on what the gravity loop decided.
    }
    VERBOSE(3, " acc_all.inside_data_region %d", acc_all.inside_data_region);
    if (!acc_all.inside_data_region)
    {
        update_openacc_structures();
    }

    VERBOSE(3, " acc_all.inside_data_region %d 0", acc_all.inside_data_region);

    DoPrimaryFirstIterationOnGPU = acc_all.go_gpu;
    should_drift = !acc_all.go_gpu;

    struct graddata_in *LiteDIn = (graddata_in *)mymalloc("LiteDI", NumPart * sizeof(struct graddata_in));

    VERBOSE(3, " acc_all.inside_data_region %d 1", acc_all.inside_data_region);

    if (DoPrimaryFirstIterationOnGPU)
    {
#pragma omp parallel for
        for (int i = 0; i < NumPart; i++)
        {
            WalkLiteP[i].Hsml = P[i].Hsml;
        }
#pragma omp parallel for
        for (int i = 0; i < NumPart; i++)
        {
            particle2in_gradients(&LiteDIn[i], i);
        }
    }
    VERBOSE(3, " acc_all.inside_data_region %d 2", acc_all.inside_data_region);

    TIMER_POP(8, "ACC-gradient_init");
    return LiteDIn;
}
