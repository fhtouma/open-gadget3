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
#ifndef SUBFIND_HPP
#define SUBFIND_HPP

typedef struct
{
    MyFloat r;
    MyFloat mass;
#ifdef LT_ADD_GAL_TO_SUB
    int index;
#ifdef DUSTATT
    MyFloat r2;
    MyFloat z;
#endif // DUSTATT
#endif // LT_ADD_GAL_TO_SUB
} sort_r2list;

#ifdef LT_ADD_GAL_TO_SUB
extern int bc_use_index[12];
extern char bc_name[12][2];
extern double CB07_used_lumdist, H0Filters, OMFilters, OLFiletrs;
#endif // LT_ADD_GAL_TO_SUB

void subfind_col_find_candidates(int num, int totgrouplen);
void subfind_reshuffle_free(void);

void read_hsml_files(float *Values, int count, enum iofields blocknr, long long nskip);
void read_hsml_files_voronoi(float *Values, int count, enum iofields blocknr, long long nskip);

void subfind_distlinklist_get_two_heads(long long ngb_index1, long long ngb_index2, long long *head,
                                        long long *head_attach);

int subfind_reshuffle_compare_ID_list_ID(const void *a, const void *b);
void read_hsml_table(void);
void get_hsml_file(long long nskip, int count, int *filenr, int *n_to_read, int *n_to_skip);
void read_subfind_ids(void);
int subfind_reshuffle_compare_ID_list_ID(const void *a, const void *b);

int subfind_distlinklist_get_tail_set_tail_increaselen(long long index, long long *tail, long long newtail);

void subfind_get_tasks(void);
void subfind_exchange(void);
void subfind_col_save_candidates_task(int totgrouplen, int num);
void subfind_col_load_candidates(int num);

void subfind(int num);
int subfind_overdensity_evaluate_dispersion(int target, int mode, int *exportflag, int *exportnodecount,
                                            int *exportindex, int *ngblist);
void *subfind_overdensity_evaluate_dispersion_primary(void *p);
void *subfind_overdensity_evaluate_dispersion_secondary(void *p);
int subfind_contamination_treefind(MyLongDouble *searchcenter, MyFloat hsml, int target, int *startnode, int mode,
                                   int *nexport, int *nsend_local, double *Mass);
int subfind_ovderdens_treefind_dispersion(MyLongDouble searchcenter[3], MyFloat hsml, int target, int *startnode,
                                          int mode, int *nexport, int *nsend_local);
int subfind_ovderdens_treefind_dispersion_threads(MyLongDouble searchcenter[3], MyFloat hsml, int target,
                                                  int *startnode, int mode, int *exportflag, int *exportnodecount,
                                                  int *exportindex, int *ngblist);
int subfind_contamination_evaluate(int target, int mode, int *nexport, int *nsend_local);
void subfind_contamination(void);
int subfind_force_treeevaluate_potential(int target, int mode, int *nexport, int *nsend_local);
#ifdef DENSITY_SPLIT_BY_TYPE
void subfind_density(int j);
#else // DENSITY_SPLIT_BY_TYPE
void subfind_density(void);
#endif // DENSITY_SPLIT_BY_TYPE
void subfind_overdensity(void);
int subfind_overdensity_evaluate(int target, int mode, int *exportflag, int *exportnodecount, int *exportindex);
void *subfind_overdensity_evaluate_primary(int thread_id, char *todo, MyFloat *left, MyFloat *right);
void *subfind_overdensity_evaluate_secondary(void *p);
double subfind_ovderdens_treefind(MyLongDouble *searchcenter, MyFloat hsml, int target, int *startnode, int mode,
                                  int *nexport, int *nsend_local);
double subfind_ovderdens_treefind_threads(MyLongDouble searchcenter[3], MyFloat hsml, int target, int *startnode,
                                          int mode, int *exportflag, int *exportnodecount, int *exportindex);
void subfind_save_densities(int num);
void subfind_save_local_densities(int num);
#ifdef DENSITY_SPLIT_BY_TYPE
void subfind_setup_smoothinglengths(int j);
int subfind_density_evaluate(int target, int mode, int *exportflag, int *exportnodecount, int *exportindex,
                             int *ngblist, MyFloat *dist2list, int tp);
int subfind_ngb_treefind_linkpairs(MyLongDouble *searchcenter, double hsml, int target, int *startnode, int mode,
                                   double *hmax, int *nexport, int *nsend_local);
int subfind_ngb_treefind_linkpairs_threads(MyLongDouble *searchcenter, double hsml, int target, int *startnode,
                                           int mode, double *hmax, int *exportflag, int *exportnodecount,
                                           int *exportindex, int *ngblist, MyFloat *dist2list);
#else // DENSITY_SPLIT_BY_TYPE
void subfind_setup_smoothinglengths(void);
int subfind_density_evaluate(int target, int mode, int *exportflag, int *exportnodecount, int *exportindex,
                             int *ngblist, MyFloat *dist2list);
#endif // DENSITY_SPLIT_BY_TYPE
void subfind_save_local_catalogue(int num);
void fill_subfind_io_buffer(void *IOBuffer, int bnr, int *offset, int nwrite);
void subfind_save_catalogues_collectively(int num);
void subfind_save_final(int num);
int subfind_linkngb_evaluate(int target, int mode, int *nexport, int *nsend_local);
int subfind_ngb_treefind_linkngb(MyLongDouble *searchcenter, double hsml, int target, int *startnode, int mode,
                                 double *hmax, int *nexport, int *nsend_local);
int subfind_ngb_treefind_linkngb_threads(MyLongDouble *searchcenter, double hsml, int target, int *startnode, int mode,
                                         double *hmax, int *exportflag, int *exportnodecount, int *exportindex,
                                         int *ngblist, MyFloat *dist2list);

int subfind_ngb_treefind_nearesttwo(MyLongDouble *searchcenter, double hsml, int target, int *startnode, int mode,
                                    double *hmax, int *nexport, int *nsend_local);

void subfind_distribute_particles(int mode);
void subfind_distribute_groups(int mode);

void subfind_unbind_independent_ones(int count);
void subfind_potential_compute(int num, struct unbind_data *d, int phase, double weakly_bound_limit);
void subfind_process_group_collectively(int num);
void subfind_process_group_collectively_subcomm(void);
int subfind_col_unbind(struct unbind_data *d, int num, int *num_non_gas);
void subfind_determine_sub_halo_properties(struct unbind_data *d, int num, int collective,
                                           struct subgroup_properties *local_group, int subindex);
void subfind_col_determine_R200(double hmr, double center[3], double *m_Mean200, double *r_Mean200, double *m_Crit200,
                                double *r_Crit200, double *m_TopHat, double *r_TopHat);
void subfind_find_linkngb(void);
int subfind_loctree_treebuild(int npart, struct unbind_data *mp);
void subfind_loctree_update_node_recursive(int no, int sib, int father);
double subfind_loctree_treeevaluate_potential(int target);
void subfind_loctree_copyExtent(void);
int subfind_locngb_treefind(MyLongDouble *xyz, int desngb, double hguess, int part_index);
void subfind_loctree_findExtent(int npart, struct unbind_data *mp);
int subfind_locngb_treefind_variable(MyLongDouble *searchcenter, double hguess, int part_index, int *numngb);
size_t subfind_loctree_treeallocate(int maxnodes, int maxpart);
void subfind_loctree_treefree(void);
void subfind_find_nearesttwo(void);
int subfind_nearesttwo_evaluate(int target, int mode, int *nexport, int *nsend_local);
int subfind_process_group_serial(int num, int gr, int offset);
int subfind_unbind(struct unbind_data *ud, int len, int *len_non_gas);
void subfind_determine_sub_halo_properties_old(struct unbind_data *ud, int num,
                                               struct subgroup_properties *local_group);
int subfind_compare_P_origindex(const void *a, const void *b);
int subfind_compare_P_GrNr_DM_Density(const void *a, const void *b);
int subfind_compare_P_GrNrGrNr(const void *a, const void *b);
int subfind_locngb_compare_key(const void *a, const void *b);
int subfind_compare_serial_candidates_subnr(const void *a, const void *b);
int subfind_compare_serial_candidates_rank(const void *a, const void *b);
int subfind_compare_dens(const void *a, const void *b);
int subfind_compare_energy(const void *a, const void *b);
int subfind_compare_grp_particles(const void *a, const void *b);
int subfind_compare_candidates_boundlength(const void *a, const void *b);
int subfind_compare_candidates_nsubs(const void *a, const void *b);
int subfind_compare_serial_candidates_boundlength(const void *a, const void *b);
int subfind_compare_P_submark(const void *a, const void *b);
int subfind_compare_dist_rotcurve(const void *a, const void *b);
int subfind_compare_binding_energy(const void *a, const void *b);
int subfind_compare_unbind_data_Potential(const void *a, const void *b);
int subfind_compare_unbind_data_seqnr(const void *a, const void *b);
int subfind_compare_densities(const void *a, const void *b);
int subfind_compare_candidates_rank(const void *a, const void *b);
int subfind_ngb_compare_dist(const void *a, const void *b);
int subfind_compare_hsml_data(const void *a, const void *b);
int subfind_compare_ID_list(const void *a, const void *b);
int subfind_compare_SubGroup_GrNr_SubNr(const void *a, const void *b);
int subfind_compare_candidates_subnr(const void *a, const void *b);
void subfind_poll_for_requests(void);
long long subfind_distlinklist_setrank_and_get_next(long long index, long long *rank);
long long subfind_distlinklist_get_rank(long long index);
void subfind_distlinklist_set_next(long long index, long long next);
void subfind_distlinklist_add_particle(long long index);
void subfind_distlinklist_add_bound_particles(long long index, int nsub);
void subfind_distlinklist_mark_particle(long long index, int target, int submark);
long long subfind_distlinklist_get_next(long long index);
long long subfind_distlinklist_get_head(long long index);
void subfind_distlinklist_set_headandnext(long long index, long long head, long long next);
void subfind_distlinklist_set_tailandlen(long long index, long long tail, int len);
void subfind_distlinklist_get_tailandlen(long long index, long long *tail, int *len);
void subfind_distlinklist_set_all(long long index, long long head, long long tail, int len, long long next);
int subfind_distlinklist_get_ngb_count(long long index, long long *ngb_index1, long long *ngb_index2);
long long subfind_distlinklist_set_head_get_next(long long index, long long head);

int get_sub_entrytype_of_block(enum siofields blocknr);
int get_values_per_sub(enum siofields blocknr);
void get_IO_Label_sub(enum siofields blocknr, char *label);
int get_datatype_in_sub(enum siofields blocknr);
int block_in_sub(enum siofields blocknr);

#ifdef LT_ADD_GAL_TO_SUB
void load_CB07_table(int IMFt, int num);
#ifdef NEW_FILTERS
void load_CB07_table_new(int IMFt);
#endif // NEW_FILTERS
void add_luminosity(int PART_index, int *FLAG_AGE, double *lum, double *lum_obs);
float ran1(long *idum);
#endif // LT_ADD_GAL_TO_SUB

#ifdef SO_BAR_INFO
int subfind_overdensity_evaluate_barinfo(int target, int mode, int *exportflag, int *exportnodecount, int *exportindex,
                                         int *ngblist);
void *subfind_overdensity_evaluate_barinfo_primary(void *p);
void *subfind_overdensity_evaluate_barinfo_secondary(void *p);
#endif // SO_BAR_INFO

#ifdef KD_ALTERNATIVE_GROUP_SORT
int GroupToTask(int i, int totngroups);
void sort_groups();
void sort_sub_groups();
void sort_ids();
#endif // KD_ALTERNATIVE_GROUP_SORT

extern int Ncollective;
extern int MaxNsubgroups;
extern int Nsubgroups;
extern int TotNsubgroups;

#ifdef SUBFIND_COUNT_BIG_HALOS
extern int Nbiggroups;
extern int TotNbiggroups;
#endif // SUBFIND_COUNT_BIG_HALOS

extern int *grouptasks, ntaskspergroup;

extern int SubThisTask, SubNTask, color, ncolors;

extern MPI_Comm SUB_COMM;
extern MPI_Comm SWAP_COMM;

extern float gasdev(long *);

#ifdef LT_METAL_COOLING_WAL
extern double Redshift, DZ;
#endif // LT_METAL_COOLING_WAL

extern struct subgroup_properties
{
    int Len;
    int GrNr;
    int SubNr;
    int SubParent;
    unsigned int Offset;
    MyIDType SubMostBoundID;
    double Mass;
    double SubVelDisp;
    double SubVmax;
    double SubVmaxRad;
    double SubHalfMass;
    double SubStelAngMom;
    double SubBval;
    double SubStelHalfMass;
    double Pos[3];
    double CM[3];
    double Vel[3];
    double Spin[3];
    double MassTab[6];
#ifdef LT_ADD_GAL_TO_SUB
    double SubLum[LT_ADD_GAL_TO_SUB];
#ifdef DUSTATT
    double SubLumAtt[LT_ADD_GAL_TO_SUB];
    double DustProfile[DUSTATT];
#endif // DUSTATT
#ifdef OBSERVER_FRAME
    double SubLumObs[LT_ADD_GAL_TO_SUB];
#endif // OBSERVER_FRAME
#endif // LT_ADD_GAL_TO_SUB
    double SubMeanAge;
    double SubMeanZStar;
    double SubSFR;
    double SubHIMass;
    double SubMeanZGas;
    double SubMeanZColdGas;
    double SubSynchrotron;
} *SubGroup;

extern struct nearest_r2_data
{
    MyFloat dist[2];
} *R2Loc;

extern struct nearest_ngb_data
{
    long long index[2];
    int count;
} *NgbLoc;

extern struct r2data
{
    MyFloat r2;
    int index;
} *R2list;

extern MyFloat *Dist2list;

#define FAC_HSML pow(All.DesNumNgb / 20.0, 1.0 / 3.0)

#endif // SUBFIND_HPP
