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
/** \file
    MPI utility functions.
*/

#include <mpi.h>
#include <string.h>
#include "../CodeBase/allvars.hpp"
#include "../CodeBase/proto.hpp"

/**
 * @brief Calculates the send and receive offsets based on send counts for MPI communication.
 *
 * This function calculates the send and receive offsets based on the send counts provided. It performs
 * an all-to-all communication to exchange the send counts with all tasks. The resulting receive counts
 * are used to compute the receive offsets. If an identical set of copies is to be sent to all tasks,
 * the send offsets will be zero for all tasks.
 *
 * @param send_count An array of integers representing the number of elements to be sent to each task.
 * @param send_offset An array of integers representing the offset for sending data to each task.
 * @param recv_count An array of integers representing the number of elements to be received from each task.
 * @param recv_offset An array of integers representing the offset for receiving data from each task.
 * @param send_identical Flag indicating whether an identical set of copies are to be sent to all tasks (0 or 1).
 * @return The total number of bytes to be received.
 *
 * @note All arrays (send_count, send_offset, recv_count, recv_offset) should be allocated with NTask size.
 */
int mpi_calculate_offsets(int *send_count, int *send_offset, int *recv_count, int *recv_offset, int send_identical)
{
    // Exchange the send/receive counts
    MPI_Alltoall(send_count, 1, MPI_INT, recv_count, 1, MPI_INT, MYMPI_COMM_WORLD);

    int nimportbytes = 0;
    recv_offset[0] = 0;
    send_offset[0] = 0;

    for (int j = 0; j < NTask; j++)
    {
        nimportbytes += recv_count[j];

        if (j > 0)
        {
            send_offset[j] = send_offset[j - 1] + (send_identical ? 0 : send_count[j - 1]);
            recv_offset[j] = recv_offset[j - 1] + recv_count[j - 1];
        }
    }
    return nimportbytes;
}

/**
 * @brief Compare function used to sort an array of int pointers into order of the pointer targets.
 *
 * This function compares two integer pointers by dereferencing them and comparing their target values.
 * It is intended to be used as a comparison function for sorting an array of int pointers.
 *
 * @param a Pointer to the first integer pointer.
 * @param b Pointer to the second integer pointer.
 * @return An integer value indicating the comparison result:
 *         - Returns -1 if the target value of 'a' is less than the target value of 'b'.
 *         - Returns +1 if the target value of 'a' is greater than the target value of 'b'.
 *         - Returns 0 if the target values of 'a' and 'b' are equal.
 */
int intpointer_compare(const void *a, const void *b)
{
    if ((**(int **)a) < (**(int **)b))
    {
        return -1;
    }

    if ((**(int **)a) > (**(int **)b))
    {
        return +1;
    }

    return 0;
}

/**
 * @brief Sorts an opaque array into increasing order of an integer field, given by the specified offset.
 *
 * This function sorts an array of opaque data based on the values of an integer field within each element.
 * (This would typically be field indicating the task.)
 * It creates a sorted copy of the data array and returns it. The original data array remains unchanged.
 *
 * @param data Pointer to the data array to be sorted.
 * @param field_offset Offset of the integer field within each element of the data array.
 * @param n_items Number of items in the data array.
 * @param item_size Size of each item in the data array.
 * @param data2ptr Pointer to store the sorted copy of the data array.
 *
 * @note The sorted copy of the data array is stored at the memory location pointed to by data2ptr.
 *       This memory needs to be freed by the caller using the myfree function.
 */
void sort_based_on_field(void *data, int field_offset, int n_items, int item_size, void **data2ptr)
{
    int **perm;
    *data2ptr = (char *)mymalloc_movable(data2ptr, "data2", n_items * item_size);
    perm = (int **)mymalloc("perm", n_items * sizeof(*perm));

    for (int i = 0; i < n_items; ++i)
    {
        perm[i] = (int *)((char *)data + i * item_size + field_offset);
    }

    qsort(perm, n_items, sizeof(*perm), intpointer_compare);
    // reorder data into data2
    for (int i = 0; i < n_items; ++i)
    {
        size_t orig_pos = ((char *)perm[i] - ((char *)data + field_offset)) / item_size;
        if (!(((char *)perm[i] - ((char *)data + field_offset)) % item_size == 0))
        {
            ENDRUN("something wrong here!");
        }
        memcpy((char *)*data2ptr + item_size * i, (char *)data + item_size * orig_pos, item_size);
    }

    myfree(perm);
}

/**
 * @brief Distributes the members in an opaque structure to the tasks based on a task field.
 *
 * This function distributes the elements of an opaque structure to different tasks based on an integer task field
 * specified by a given offset into the structure. The task field must have an int type.
 * It updates the size of the data array (`n_items`) and may reallocate memory if necessary based on the maximum size
 * of the data array (`max_n`).
 *
 * @param data Pointer to the data array containing the opaque structures to be distributed.
 * @param task_offset Offset of the task field within each element of the data array.
 * @param n_items Pointer to the number of items in the data array. This value is updated to the new size of the data
 * after distribution.
 * @param max_n Pointer to the maximum allocated size of the data array. This value may be updated if reallocation is
 * necessary.
 * @param item_size Size of each item in the data array.
 *
 * @note This function assumes that the task field is an integer type and that the tasks are represented by unique
 * integer values. It reallocates memory for the data array if it is too small to accommodate the distributed data.
 *       After distribution, each task will receive a subset of the elements from the original data array.
 *       The original data array is modified in place to store the distributed elements.
 *       Memory allocated for the sorted copy of the data array (`data2`) is freed after distribution.
 */
void mpi_distribute_items_to_tasks(void *data, int task_offset, int *n_items, int *max_n, int item_size)
{
    for (int i = 0; i < NTask; i++)
        Send_count[i] = 0;

    for (int i = 0; i < *n_items; i++) /* find Send_count for each task */
    {
        int task = *((int *)((char *)data + i * item_size + task_offset));
        if (!(task >= 0 && task < NTask))
        {
            ENDRUN("wrong task number!");
        }
        Send_count[task] += item_size;
    }

    void *data2;
    sort_based_on_field(data, task_offset, *n_items, item_size, &data2); /* sort data based on target task */

    int nimportbytes = mpi_calculate_offsets(Send_count, Send_offset, Recv_count, Recv_offset,
                                             0); /* calculate offsets of send and receive buffers */
    if (nimportbytes % item_size != 0)
    {
        ENDRUN("should not happen!");
    }
    int nimport = nimportbytes / item_size;

    if (*max_n < nimport) /* realloc data if too small */
    {
        data = (char *)myrealloc_movable(data, nimportbytes);
        *max_n = nimport;
    }

    MPI_Alltoallv(data2, Send_count, Send_offset, MPI_BYTE, data, Recv_count, Recv_offset, MPI_BYTE,
                  MYMPI_COMM_WORLD); /* exchange data */

    myfree(data2);

    *n_items = nimport;
}
