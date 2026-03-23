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

#include "pm.hpp"

#ifdef PMGRID
/**
 * @brief Divide a range into pieces for parallel processing.
 *
 * This function divides a range into multiple pieces for parallel processing
 * and calculates the starting index and count for a specific piece.
 *
 * @param N Total number of elements in the range.
 * @param pieces Number of pieces to divide the range into.
 * @param index Index of the current piece (starting from 0).
 * @param[out] first Pointer to the variable to store the starting index of the current piece.
 * @param[out] count Pointer to the variable to store the number of elements in the current piece.
 */
void pm_divide_threads(int N, int pieces, int index, int *first, int *count)
{
    int avg = (N - 1) / pieces + 1;
    int exc = pieces * avg - N;
    int indexlastsection = pieces - exc;

    if (index < indexlastsection)
    {
        *first = index * avg;
        *count = avg;
    }
    else
    {
        *first = index * avg - (index - indexlastsection);
        *count = avg - 1;
    }
}

/**
 * @brief Transpose a 3D field across MPI tasks along the x-axis.
 *
 * This function transposes a 3D field across MPI tasks along the x-axis. Each MPI task
 * holds a portion of the field, and the transposed result is stored in a scratch array,
 * which is then sent back to the corresponding tasks.
 *
 * @param mode The mode of the operation (e.g., periodic boundary conditions).
 * @param field The original 3D field to be transposed.
 * @param scratch A scratch array used for intermediate storage during transposition.
 * @param fft_params Struct containing FFT parameters and task-specific information.
 */
void pm_transposeA(int mode, fftw_real *field, fftw_real *scratch, struct fftw_parameters *fft_params)
{
    /*
       for(int task = 0; task < NTask; task++)
       for(int x = 0; x < fft_params->nslab_x; x++)
     */
    int ntask_times_nslab_x = NTask * fft_params->nslab_x;

    // Parallelize the transposition loop over task and x indices
#pragma omp parallel for
    for (int i = 0; i < ntask_times_nslab_x; i++)
    {
        int x = i % fft_params->nslab_x;
        int task = (i - x) / fft_params->nslab_x;
        // Iterate over y and z dimensions to perform transposition
        for (int y = fft_params->first_slab_of_task[task];
             y < fft_params->first_slab_of_task[task] + fft_params->slabs_per_task[task]; y++)
        {
            for (int z = 0; z < fft_params->grid; z++)
            {
                // Transpose field element and store in scratch array
                scratch[fft_params->grid *
                            (fft_params->first_slab_of_task[task] * fft_params->nslab_x +
                             x * fft_params->slabs_per_task[task] + (y - fft_params->first_slab_of_task[task])) +
                        z] = field[INDEX(fft_params, x, y, z)];
            }
        }
    }
    // Exchange transposed data among MPI tasks
    for (int ngrp = 0; ngrp < (1 << PTask); ngrp++)
    {
        int task = ThisTask ^ ngrp;

        if (task < NTask)
        {
            // Send and receive transposed data between tasks
            MPI_Sendrecv(scratch + fft_params->grid * fft_params->first_slab_of_task[task] * fft_params->nslab_x,
                         fft_params->grid * fft_params->nslab_x * fft_params->slabs_per_task[task] * sizeof(fftw_real),
                         MPI_BYTE, task, TAG_KEY,
                         field + fft_params->grid * fft_params->first_slab_of_task[task] * fft_params->nslab_x,
                         fft_params->grid * fft_params->nslab_x * fft_params->slabs_per_task[task] * sizeof(fftw_real),
                         MPI_BYTE, task, TAG_KEY, MYMPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
    }
}

/**
 * @brief Transpose a 3D field across MPI tasks along the x-axis.
 *
 * This function transposes a 3D field across MPI tasks along the x-axis. Each MPI task
 * holds a portion of the field, and the transposed result is stored in a scratch array,
 * which is then sent back to the corresponding tasks.
 *
 * @param mode The mode of the operation (e.g., periodic boundary conditions).
 * @param field The original 3D field to be transposed.
 * @param scratch A scratch array used for intermediate storage during transposition.
 * @param fft_params Struct containing FFT parameters and task-specific information.
 */
void pm_transposeB(int mode, fftw_real *field, fftw_real *scratch, struct fftw_parameters *fft_params)
{
    // Exchange original data with transposed data among MPI tasks
    for (int ngrp = 0; ngrp < (1 << PTask); ngrp++)
    {
        int task = ThisTask ^ ngrp;

        if (task < NTask)
        {
            // Send and receive transposed data between tasks
            MPI_Sendrecv(field + fft_params->grid * fft_params->first_slab_of_task[task] * fft_params->nslab_x,
                         fft_params->grid * fft_params->nslab_x * fft_params->slabs_per_task[task] * sizeof(fftw_real),
                         MPI_BYTE, task, TAG_KEY,
                         scratch + fft_params->grid * fft_params->first_slab_of_task[task] * fft_params->nslab_x,
                         fft_params->grid * fft_params->nslab_x * fft_params->slabs_per_task[task] * sizeof(fftw_real),
                         MPI_BYTE, task, TAG_KEY, MYMPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
    }

    /*
       for(int task = 0; task < NTask; task++)
       for(int x = 0; x < fft_params->nslab_x; x++)
     */

    // Parallelize the transposition loop over task and x indices
    int ntask_times_nslab_x = NTask * fft_params->nslab_x;
#pragma omp parallel for
    for (int i = 0; i < ntask_times_nslab_x; i++)
    {
        // Calculate task and x indices from the loop index
        int x = i % fft_params->nslab_x;
        int task = (i - x) / fft_params->nslab_x;

        // Iterate over y and z dimensions to perform transposition
        for (int y = fft_params->first_slab_of_task[task];
             y < fft_params->first_slab_of_task[task] + fft_params->slabs_per_task[task]; y++)
        {
            for (int z = 0; z < fft_params->grid; z++)
            {
                // Transpose field element and store in original array
                field[INDEX(fft_params, x, y, z)] =
                    scratch[fft_params->grid *
                                (fft_params->first_slab_of_task[task] * fft_params->nslab_x +
                                 x * fft_params->slabs_per_task[task] + (y - fft_params->first_slab_of_task[task])) +
                            z];
            }
        }
    }
}

#endif // PMGRID
