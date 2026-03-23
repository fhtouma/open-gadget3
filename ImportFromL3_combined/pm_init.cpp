/**
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief routines for periodic PM-force computation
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
 */

#include "pm.hpp"
#include <vector>

#ifdef PMGRID
/**
 * @brief Initializes the Particle-Mesh (PM) method.
 *
 * This function sets up the FFT parameters and allocates memory for the nonperiodic kernel
 * used in the PM method. It initializes FFT plans for periodic and nonperiodic cases,
 * allocates memory for the kernel, and computes the total memory allocated.
 */
void pm_init(void)
{
    double bytes_tot = 0.0;
    size_t bytes;

    /* Set up the FFTW plans */

#ifdef PERIODIC
    pm_fftw_init(PMGRID, &fft_params_periodic);
#endif // PERIODIC

#if !defined(PERIODIC) || defined(PLACEHIGHRESREGION)
    pm_fftw_init(GRID, &fft_params_nonperiodic);
#endif // !defined(PERIODIC) || defined(PLACEHIGHRESREGION)

#ifndef PERIODIC
    if (!(kernel[0] =
              (fftw_real *)mymalloc("kernel[0]", bytes = fft_params_nonperiodic.maxfftsize * sizeof(fftw_real))))
    {
        ENDRUN("PM:failed to allocate memory for `FFT-kernel[0]' (%g MB).", bytes / (1024.0 * 1024.0));
    }
    bytes_tot += bytes;
    fft_of_kernel[0] = (FFTW(complex) *)kernel[0];
#endif // PERIODIC

#ifdef PLACEHIGHRESREGION
    if (!(kernel[1] =
              (fftw_real *)mymalloc("kernel[1]", bytes = fft_params_nonperiodic.maxfftsize * sizeof(fftw_real))))
    {
        ENDRUN("PM: failed to allocate memory for `FFT-kernel[1]' (%g MB).", bytes / (1024.0 * 1024.0));
    }
    bytes_tot += bytes;
    fft_of_kernel[1] = (FFTW(complex) *)kernel[1];
#endif // PLACEHIGHRESREGION

    VERBOSE(0, "PM: Allocated %g MByte for FFT kernel(s).", bytes_tot / (1024.0 * 1024.0));
}

/**
 * @brief Initializes the FFT parameters for the Particle-Mesh method.
 *
 * This function sets up the FFT parameters required for the Particle-Mesh (PM) method,
 * including grid size, MPI communication, and memory allocation. It computes the local FFT size
 * and the slabs per task based on the grid size and MPI communicator. Additionally, it calculates
 * the smallest slab size and the maximum FFT size across all tasks.
 *
 * @param grid The size of the FFT grid.
 * @param fft_params Pointer to the FFT parameters structure to be initialized.
 */
void pm_fftw_init(int grid, struct fftw_parameters *fft_params)
{

    // int slab_to_task_local[grid];
    std::vector<int> slab_to_task_local(grid);

    /* Set up the FFTW plan files. */
    FFTW(mpi_init)();
#ifdef _OPENMP
    FFTW(init_threads)();
#endif // _OPENMP

    fft_params->grid = grid;
    fft_params->gridz = fft_params->grid / 2 + 1;
    fft_params->grid2 = 2 * fft_params->gridz;

    fft_params->fftsize = FFTW(mpi_local_size_3d_transposed)(
        fft_params->grid, fft_params->grid, fft_params->grid2, MYMPI_COMM_WORLD, &fft_params->nslab_x,
        &fft_params->slabstart_x, &fft_params->nslab_y, &fft_params->slabstart_y);

    dofftw = fft_params->nslab_x;
    VERBOSE(2, "Task %d: (pm_init) dofftw=%d ", ThisTask, dofftw);

    fft_params->fftsize *= 2;

    VERBOSE(1, "PM: init (Task 0: fftsize=%td nslab_x=%td slabstart_x=%td, nslab_y=%td slabstart_y=%td)  ",
            fft_params->fftsize, fft_params->nslab_x, fft_params->slabstart_x, fft_params->nslab_y,
            fft_params->slabstart_y);

    for (int i = 0; i < grid; i++)
    {
        slab_to_task_local[i] = 0;
    }

    for (int i = 0; i < fft_params->nslab_x; i++)
    {
        slab_to_task_local[fft_params->slabstart_x + i] = ThisTask;
    }

    fft_params->slab_to_task = (int *)mymalloc("slab_to_task", grid * sizeof(int));
    MPI_Allreduce(slab_to_task_local.data(), fft_params->slab_to_task, grid, MPI_INT, MPI_SUM, MYMPI_COMM_WORLD);

    fft_params->slabs_per_task = (int *)mymalloc("slabs_per_task", NTask * sizeof(int));
    fft_params->first_slab_of_task = (int *)mymalloc("first_slab_of_task", NTask * sizeof(int));

#ifndef NO_AINT_IN_MPI
    VERBOSE(
        2,
        "fftw_params->nslap_x (and others) are of type ptrdiff_t and therefore needs MPI_AINT in the "
        "Allreduce.\nHowever, some old MPI implementation seems to fail on this.\nIf the code produces a Segmentation "
        "fault here, switch on NO_AINT_IN_MPI to use MPI_INT\n(although it is formally wrong it seems to work). ");

    MPI_Allreduce(&fft_params->nslab_x, &fft_params->smallest_slab, 1, MPI_AINT, MPI_MIN, MYMPI_COMM_WORLD);
    // I m almost sure that formally once would need to use AINT for the send type here as well, but seems to fail
    MPI_Allgather(&fft_params->nslab_x, 1, MPI_INT, fft_params->slabs_per_task, 1, MPI_INT, MYMPI_COMM_WORLD);
    MPI_Allgather(&fft_params->slabstart_x, 1, MPI_INT, fft_params->first_slab_of_task, 1, MPI_INT, MYMPI_COMM_WORLD);
    MPI_Allreduce(&fft_params->fftsize, &fft_params->maxfftsize, 1, MPI_AINT, MPI_MAX, MYMPI_COMM_WORLD);
#else // NO_AINT_IN_MPI
    MPI_Allreduce(&fft_params->nslab_x, &fft_params->smallest_slab, 1, MPI_INT, MPI_MIN, MYMPI_COMM_WORLD);
    MPI_Allgather(&fft_params->nslab_x, 1, MPI_INT, fft_params->slabs_per_task, 1, MPI_INT, MYMPI_COMM_WORLD);
    MPI_Allgather(&fft_params->slabstart_x, 1, MPI_INT, fft_params->first_slab_of_task, 1, MPI_INT, MYMPI_COMM_WORLD);
    MPI_Allreduce(&fft_params->fftsize, &fft_params->maxfftsize, 1, MPI_INT, MPI_MAX, MYMPI_COMM_WORLD);
#endif // NO_AINT_IN_MPI

    VERBOSE(3, "done ... ");
}

/**
 * @brief This function initializes the FFTW library for the PM calculation
 *
 * This function determines the particle extension of all particles, and for
 * those types selected with PLACEHIGHRESREGION if this is used, and then
 * determines the boundaries of the non-periodic FFT-mesh that can be placed
 * on this region. Note that a sufficient buffer region at the rim of the
 * occupied part of the mesh needs to be reserved in order to allow a correct
 * finite differencing using a 4-point formula. In addition, to allow
 * non-periodic boundaries, the actual FFT mesh used is twice as large in
 * each dimension compared with PMGRID.
 */
void pm_init_regionsize(void)
{
    /* find enclosing rectangle */
#if !defined(PERIODIC) || defined(PLACEHIGHRESREGION)
    double meshinner[2], xmin[2][3], xmax[2][3];

    for (int j = 0; j < 3; j++)
    {
        xmin[0][j] = xmin[1][j] = 1.0e36;
        xmax[0][j] = xmax[1][j] = -1.0e36;
    }

    for (int i = 0; i < NumPart; i++)
        for (int j = 0; j < 3; j++)
        {
            if (P[i].Pos[j] > xmax[0][j])
            {
                xmax[0][j] = P[i].Pos[j];
            }
            if (P[i].Pos[j] < xmin[0][j])
            {
                xmin[0][j] = P[i].Pos[j];
            }

#ifdef PLACEHIGHRESREGION
            if (((1 << P[i].Type) & (PLACEHIGHRESREGION)))
            {
                if (P[i].Pos[j] > xmax[1][j])
                {
                    xmax[1][j] = P[i].Pos[j];
                }
                if (P[i].Pos[j] < xmin[1][j])
                {
                    xmin[1][j] = P[i].Pos[j];
                }
            }
#endif
        }

    MPI_Allreduce(xmin, All.Xmintot, 6, MPI_DOUBLE, MPI_MIN, MYMPI_COMM_WORLD);
    MPI_Allreduce(xmax, All.Xmaxtot, 6, MPI_DOUBLE, MPI_MAX, MYMPI_COMM_WORLD);

    for (int j = 0; j < 2; j++)
    {
        All.TotalMeshSize[j] = All.Xmaxtot[j][0] - All.Xmintot[j][0];
        All.TotalMeshSize[j] = DMAX(All.TotalMeshSize[j], All.Xmaxtot[j][1] - All.Xmintot[j][1]);
        All.TotalMeshSize[j] = DMAX(All.TotalMeshSize[j], All.Xmaxtot[j][2] - All.Xmintot[j][2]);
#ifdef ENLARGEREGION
        All.TotalMeshSize[j] *= ENLARGEREGION;
#endif // ENLARGEREGION

        /* symmetrize the box onto the center */
        for (int i = 0; i < 3; i++)
        {
            All.Xmintot[j][i] = (All.Xmintot[j][i] + All.Xmaxtot[j][i]) / 2 - All.TotalMeshSize[j] / 2;
            All.Xmaxtot[j][i] = All.Xmintot[j][i] + All.TotalMeshSize[j];
        }
    }

    /* this will produce enough room for zero-padding and buffer region to
       allow finite differencing of the potential  */

    for (int j = 0; j < 2; j++)
    {
        meshinner[j] = All.TotalMeshSize[j];
        All.TotalMeshSize[j] *= 2.001 * (GRID) / ((double)(GRID - 2 - 8));
    }

    /* move lower left corner by two cells to allow finite differencing of the potential by a 4-point function */

    for (int j = 0; j < 2; j++)
    {
        for (int i = 0; i < 3; i++)
        {
            All.Corner[j][i] = All.Xmintot[j][i] - 2.0005 * All.TotalMeshSize[j] / GRID;
            All.UpperCorner[j][i] = All.Corner[j][i] + (GRID / 2 - 1) * (All.TotalMeshSize[j] / GRID);
        }
    }

#endif // !defined(PERIODIC) || defined(PLACEHIGHRESREGION)

    for (int i = 0; i < 3; i++)
    {
        All.Corner[2][i] = 0.0;
        All.UpperCorner[2][i] = All.BoxSize;
    }
    All.TotalMeshSize[2] = All.BoxSize;

#ifndef PERIODIC
    All.Asmth[0] = Asmth * All.TotalMeshSize[0] / GRID;
    All.Rcut[0] = Rcut * All.Asmth[0];
#else // PERIODIC
    All.Asmth[0] = Asmth * All.BoxSize / PMGRID;
    All.Rcut[0] = Rcut * All.Asmth[0];
#endif // PERIODIC

#ifdef PLACEHIGHRESREGION
    All.Asmth[1] = Asmth * All.TotalMeshSize[1] / GRID;
    All.Rcut[1] = Rcut * All.Asmth[1];
#endif // PLACEHIGHRESREGION

#ifdef PLACEHIGHRESREGION
    if (2 * All.TotalMeshSize[1] / GRID < All.Rcut[0])
    {
        All.TotalMeshSize[1] = 2 * (meshinner[1] + 2 * All.Rcut[0]) * (GRID) / ((double)(GRID - 2));

        for (int i = 0; i < 3; i++)
        {
            All.Corner[1][i] = All.Xmintot[1][i] - 1.0001 * All.Rcut[0];
            All.UpperCorner[1][i] = All.Corner[1][i] + (GRID / 2 - 1) * (All.TotalMeshSize[1] / GRID);
        }

        if (2 * All.TotalMeshSize[1] / GRID > All.Rcut[0])
        {
            All.TotalMeshSize[1] = 2 * (meshinner[1] + 2 * All.Rcut[0]) * (GRID) / ((double)(GRID - 10));

            for (int i = 0; i < 3; i++)
            {
                All.Corner[1][i] = All.Xmintot[1][i] - 1.0001 * (All.Rcut[0] + 2 * All.TotalMeshSize[1] / GRID);
                All.UpperCorner[1][i] = All.Corner[1][i] + (GRID / 2 - 1) * (All.TotalMeshSize[1] / GRID);
            }
        }

        All.Asmth[1] = Asmth * All.TotalMeshSize[1] / GRID;
        All.Rcut[1] = Rcut * All.Asmth[1];
    }
#endif // PLACEHIGHRESREGION

#ifndef PERIODIC
    VERBOSE(2, "Allowed region for isolated PM mesh (coarse): ");
    VERBOSE(2, "(%g|%g|%g)  -> (%g|%g|%g)   ext=%g  totmeshsize=%g  meshsize=%g  ", All.Xmintot[0][0],
            All.Xmintot[0][1], All.Xmintot[0][2], All.Xmaxtot[0][0], All.Xmaxtot[0][1], All.Xmaxtot[0][2], meshinner[0],
            All.TotalMeshSize[0], All.TotalMeshSize[0] / GRID);
#endif // PERIODIC
#ifdef PLACEHIGHRESREGION
    VERBOSE(2, "Allowed region for isolated PM mesh (high-res): ");
    VERBOSE(2, "(%g|%g|%g)  -> (%g|%g|%g)   ext=%g  totmeshsize=%g  meshsize=%g  ", All.Xmintot[1][0],
            All.Xmintot[1][1], All.Xmintot[1][2], All.Xmaxtot[1][0], All.Xmaxtot[1][1], All.Xmaxtot[1][2], meshinner[1],
            All.TotalMeshSize[1], All.TotalMeshSize[1] / GRID);
#endif // PLACEHIGHRESREGION
}

#endif // PMGRID
