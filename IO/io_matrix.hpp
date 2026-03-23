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

#include <vector>
#include "../CodeBase/verbose.hpp"

#ifndef IO_MATRIX_HPP
#define IO_MATRIX_HPP

// Class containing the IO matrix and related functions
class IO_Matrix_class
{
  public:
    // Variable containing the matrix and its values
    std::vector<std::vector<int>> IOmatrix;

    // Constructor to create matrix whenever class is initialised
    IO_Matrix_class(FILE *FdMuppi)
    {
        IOmatrix = create_IO_matrix(FdMuppi);
    }

    // Destructor
    ~IO_Matrix_class()
    {
        // Clear the matrix explicitly (not strictly necessary but ensures cleanup)
        IOmatrix.clear();
    }

    /**
     * @brief Determines the matrix index based on the restart flag.
     *
     * This function calculates and returns a matrix index based on the provided
     * restart flag value.
     *
     * @param RestartFlag Reference to an integer indicating the type of restart:
     *                   - 0: Starting from initial conditions (ICs).
     *                   - 1: Starting from restart files.
     *                   - 2: Starting from snapshot or running subfind on snapshot.
     *                   - 3: Running subfind on snapshot.
     *                   - 4: Writing file or converting snapshot.
     *                   - 5: Get power spectra
     *                   - 6: ???
     * @return An integer representing the matrix index determined by the RestartFlag.
     *
     * @throws ENDRUN_ANY If RestartFlag is not within the allowed range (0-6).
     */
    int get_matrix_ind(int &RestartFlag)
    {
        int matrix_ind = 0;
        switch (RestartFlag)
        {
        case 0: // starting from ICs
            matrix_ind = 0;
            break;
        case 1: // starting from restart files
            matrix_ind = 1;
            break;
        case 2: // starting from snapshot
            matrix_ind = 2;
            break;
        case 3: // running subfind on snapshot
            matrix_ind = 2;
            break;
        case 4: // writing file and converting snapshot
            matrix_ind = 3;
            break;
        case 5: // Get power spectra
            matrix_ind = 4;
            break;
        case 6: // Gas correlation function
            matrix_ind = 4;
            break;
        default:
            ENDRUN_ANY("RestartFlag not within allowed range.");
        }
        return matrix_ind;
    }

  private:
    /**
     * @brief Creates an IO matrix indicating whether each block should be read or written under different conditions.
     *
     * This function generates a matrix with `1/0` values representing whether each block of data should be read or
     * written based on various start/restart conditions. The matrix has dimensions `len_flags` x 6, where `len_flags`
     * is the number of possible IO blocks (`IO_LASTENTRY`), and each column represents a specific condition:
     * - Column 0: Read from initial conditions (IC) file.
     * - Column 1: Read from a restart file.
     * - Column 2: Read from a snapshot file.
     * - Column 3: Write to a file.
     * - Column 4: Read from a "spectra" type file.
     *
     * The function works as follows:
     * - Initializes a matrix of size `len_flags x 5` filled with zeros.
     * - Iterates over all potential IO blocks.
     * - For each block, checks if the block is present in the file using `blockpresent`.
     * - Fills the matrix by calling specific functions to determine the read/write status for each block under the
     * given conditions:
     *   - General read conditions using `fill_matrix_read_exclude_general`.
     *   - Specific conditions for reading from IC files, restart files, snapshot files, and spectra files.
     *   - Writing conditions using `fill_matrix_write`.
     *
     * @param FdMuppi A pointer to the auxiliary file used for MUPPI-related blocks.
     *
     * @return std::vector<std::vector<int>> A 2D vector representing the IO matrix with `1/0` values for each block
     * under each condition.
     */
    std::vector<std::vector<int>> create_IO_matrix(FILE *FdMuppi)
    {
        enum iofields blocknr;

        // get len of IO-flags
        int len_flags = IO_LASTENTRY;

        // create matrix filled with 0 indicating that no block should be read or written
        std::vector<std::vector<int>> io_matrix(
            len_flags, std::vector<int>(5, 0)); // 3 dim for restart from ic, restart from restart file, restart from
                                                // snapshot and 3 more for write, and the spectra case -> 5 dim in total

        // fill matrix by iterating thorugh all potential IO-flags
        for (int bnr = 0; bnr < len_flags; bnr++)
        {
            blocknr = (enum iofields)bnr;

            if (blockpresent(blocknr)) // check if flag is availiable in file
            {
                // special cases for restart/start conditions
                io_matrix[blocknr][0] = fill_matrix_read_ic(blocknr); // 0 = start from ic
                io_matrix[blocknr][1] = fill_matrix_read_restart(blocknr); // 1 = restart from restart file
                io_matrix[blocknr][2] = fill_matrix_read_snap(blocknr); // 2 = restart from snap
                // write conditions
                io_matrix[bnr][3] = fill_matrix_write(blocknr); // 3 = write
                // spectra / gas correlation function
                io_matrix[blocknr][4] = fill_matrix_read_spectra(blocknr); // 5 = restart for spectra

                // general settings for all restart/start conditions
                for (int i = 0; i < 3; i++)
                {
                    int temp = fill_matrix_read_exclude_general(blocknr, FdMuppi);
                    // only update matrix if io field shoud be excluded in general
                    if (temp == 0)
                    {
                        io_matrix[bnr][i] = temp;
                    }
                    // else do nothing and the values remains 1
                }
            }
            // if block is not present value remains 0
        }

        // return filled matrix
        return io_matrix;
    }

    /**
     * @brief Determines whether a specific data block should be read from the initial conditions file.
     *
     * This function checks the type of the data block specified by the `blocknr` parameter
     * against various conditions, returning 0 if the block should be ignored and 1 if it should be read.
     *
     * Add blocks which are not supposed to be read from the initial conditions file here.
     *
     * @param blocknr An enumeration value of type `iofields` representing the data block to check.
     * @return int Returns 1 if the block should be read, 0 if it should be ignored.
     */
    int fill_matrix_read_ic(enum iofields &blocknr)
    {
        // if(RestartFlag == 0)

        // if block is present ... else return 0

#ifdef NO_UTHERM_IN_IC_FILE
        if (blocknr == IO_U)
        {
            return 0;
        }
#endif // NO_UTHERM_IN_IC_FILE

#ifndef CHEMISTRY
        if (blocknr > IO_U && blocknr != IO_BFLD
#ifdef READ_HSML
            && blocknr != IO_HSML
#endif // READ_HSML
#ifdef GT_DUST
            && blocknr != IO_DFRC && blocknr != IO_DVEL && blocknr != IO_DRAG
#endif // GT_DUST
#ifdef LMB_SPECTRAL_CRs_FROM_ICS
            && blocknr != IO_LMBCR_pNORM && blocknr != IO_LMBCR_eNORM && blocknr != IO_LMBCR_pSLOPE &&
            blocknr != IO_LMBCR_eSLOPE && blocknr != IO_LMBCR_pCUT && blocknr != IO_LMBCR_eCUT
#endif // LMB_SPECTRAL_CRs_FROM_ICS
#ifdef READ_RHO_OLD
            && blocknr != IO_RHO_OLD
#endif // READ_RHO_OLD
#ifdef READ_MACH
            && blocknr != IO_MACH
#endif // READ_MACH
#if defined(BHMASS_IN_ICS) && defined(BLACK_HOLES)
            && blocknr != IO_BHMASS
#endif // defined(BHMASS_IN_ICS) && defined(BLACK_HOLES)
#if defined(BHSPIN_IN_ICS) && defined(BLACK_HOLES)
            && blocknr != IO_BHSPIN
#endif // defined(BHMASS_IN_ICS) && defined(BLACK_HOLES)
#ifdef LT_Zs_IN_IC
#ifdef LT_STELLAREVOLUTION
            && blocknr != IO_Zs
#endif // LT_STELLAREVOLUTION
#endif // LT_Zs_IN_IC
        )
#else // CHEMISTRY
        if (blocknr > IO_HM)
#endif // CHEMISTRY
            return 0; /* ignore all other blocks in initial conditions */

#ifdef BINISET
        if (blocknr == IO_BFLD)
        {
            return 0;
        }
#endif // BINISET

#if defined(UM_CHEMISTRY) && defined(UM_CHEMISTRY_INISET)
        if (blocknr == IO_NE || blocknr == IO_NH || blocknr == IO_HII || blocknr == IO_HM || blocknr == IO_HeI ||
            blocknr == IO_HeII || blocknr == IO_HeIII || blocknr == IO_H2I || blocknr == IO_H2II || blocknr == IO_HD ||
            blocknr == IO_DI || blocknr == IO_DII || blocknr == IO_HeHII)
        {
            return 0;
        }
#endif // defined (UM_CHEMISTRY) && defined (UM_CHEMISTRY_INISET)

        return 1;
    }

    /**
     * @brief Determines whether a specific data block should be read when restarting from a snapshot file.
     *
     * This function checks the type of the data block specified by the `blocknr` parameter and decides
     * whether to skip or include the block during the matrix fill operation when restarting from a snapshot file.
     * The function returns 0 if the block should be ignored and 1 if it should be read.
     *
     * Add blocks to be excluded from reading here.
     *
     * @param blocknr An enumeration value of type `iofields` representing the data block to check.
     * @return int Returns 1 if the block should be read, 0 if it should be ignored.
     */
    int fill_matrix_read_snap(enum iofields &blocknr)
    {
        // if(RestartFlag == 2)
#ifdef OUTPUTACCELERATION
        if (blocknr == IO_ACCEL)
        {
            return 0;
        }
#endif // OUTPUTACCELERATION

        if (blocknr == IO_DELAYTIME)
        {
            return 0;
        }

#ifdef OUTPUTCOOLRATE
        if (blocknr == IO_COOLRATE)
        {
            return 0;
        }
#endif // OUTPUTCOOLRATE

#ifdef OUTPUTCOOLTIME
        if (blocknr == IO_COOLTIME)
        {
            return 0;
        }
#endif // OUTPUTCOOLTIME

#ifdef SUBFIND
        if (blocknr == IO_HSMS)
        {
            return 0;
        }
#endif // SUBFIND

        if (blocknr == IO_MAINHALO)
        {
            return 0;
        }

        return 1;
    }

    /**
     * @brief Determines whether a specific data block should be read when restarting from a restart file.
     *
     * This function is intended to be used when filling a matrix during a restart from a restart file.
     * Given the block specified by `blocknr`, the function currently allows all blocks to be read by returning 1
     * unconditionally.
     *
     * In case you dont want a certain block to read at a restart from a restart file, add it here.
     *
     * @param blocknr An enumeration value of type `iofields` representing the data block to check.
     * @return int returns 1, indicating that the block should be read.
     */
    int fill_matrix_read_restart(enum iofields &blocknr)
    {
        // if(RestartFlag == 1)
        return 1;
    }

    /**
     * @brief Determines whether a specific data block should be read when processing a "spectra" type file.
     *
     * This function is used to decide whether to read certain data blocks when filling a matrix from a "spectra" type
     * file, The function returns 0 for blocks that are not needed beyond the mass block, and 1 for others.
     *
     * Add blocks to be excluded from reading here.
     *
     * @param blocknr An enumeration value of type `iofields` representing the data block to check.
     * @return int Returns 1 if the block should be read, 0 if it should be ignored.
     */
    int fill_matrix_read_spectra(enum iofields &blocknr)
    {
        // RestartFlag == 5 &&
        if (blocknr > IO_MASS)
        { /* if we only do power spectra, we don't need to read other blocks beyond the mass */
            return 0;
        }
        return 1;
    }

    /**
     * @brief Determines whether a specific data block should be written to a file during matrix filling.
     *
     * This function is used to decide whether to include a specific data block when writing to a file.
     * The function returns 0 for blocks that should not be written and 1 for blocks that should be included.
     *
     * Add blocks to be excluded from writing here.
     *
     * @param blocknr An enumeration value of type `iofields` representing the data block to check.
     * @return int Returns 1 if the block should be written, 0 if it should be ignored.
     */
    int fill_matrix_write(enum iofields &blocknr)
    {
        // add exeptions for block which shouldnt be written here
        if (blocknr == IO_SECONDORDERMASS)
        {
            return 0;
        }

        return 1;
    }

    /**
     * @brief Determines whether a specific data block should be excluded from reading, independent of file type.
     *
     * This function is used to exclude certain data blocks from being read, based on specific conditions
     * and compile-time flags. It returns 0 for blocks that should be excluded and 1 for all others.
     *
     * If you dont want a block to be read at all, add it here.
     *
     * @param blocknr An enumeration value of type `iofields` representing the data block to check.
     * @param FdMuppi A pointer to the auxiliary file used for MUPPI-related blocks. If `FdMuppi` is `nullptr`, relevant
     * blocks are excluded.
     * @return int Returns 1 if the block should be read, 0 if it should be excluded.
     */
    int fill_matrix_read_exclude_general(enum iofields &blocknr, FILE *FdMuppi)
    {
        // stuff thats always excluded from reading
#ifdef GM_STARDENSITY /* no need to read these in input */
        if (blocknr == IO_RHOSTAR || blocknr == IO_HSMLSTAR || blocknr == IO_NEIGHSTAR)
        {
            return 0;
        }
#endif // GM_STARDENSITY

#ifdef LT_STELLAREVOLUTION
#ifdef LT_TRACK_CONTRIBUTES
        if (blocknr == IO_CONTRIB && FdTrck == 0x0)
        {
            VERBOSE(0, "auxiliary file for block %d not present ", blocknr);
            return 0;
        }
#endif // LT_TRACK_CONTRIBUTES
#endif // LT_STELLAREVOLUTION

#ifdef GM_MUPPI
        if ((blocknr == IO_FB_EOUT || blocknr == IO_FB_EREC || blocknr == IO_FB_CLOCK || blocknr == IO_FB_E_TOT_0 ||
             blocknr == IO_FB_TDYN || blocknr == IO_FB_TCOOL || blocknr == IO_FB_TSTARTMP ||
             blocknr == IO_FB_EKINREC) &&
            FdMuppi == 0x0)
        {
            VERBOSE(0, "auxiliary file for block %d not present ", blocknr);
            return 0;
        }
#endif // GM_MUPPI

#ifdef ADAPTGRAVSOFT
        if (blocknr == IO_AGS_SOFT || blocknr == IO_AGS_DENS || blocknr == IO_AGS_ZETA || blocknr == IO_AGS_OMEGA ||
            blocknr == IO_AGS_NGBS || blocknr == IO_AGS_CORR)
        {
            return 0;
        }
#endif // ADAPTGRAVSOFT

        if (blocknr == IO_HSMS)
        {
            return 0;
        }

        if (blocknr == IO_TSTP)
        {
            return 0;
        }

#ifdef SUBFIND_RESHUFFLE_AND_POTENTIAL
        if (blocknr == IO_POT)
        {
            return 0;
        }
#endif // SUBFIND_RESHUFFLE_AND_POTENTIAL

#ifndef LS_BLACK_HOLES_SPIN_EVOLUTION
        if (blocknr == IO_BHSPIN)
        {
            return 0;
        }

        if (blocknr == IO_BHETADISK)
        {
            return 0;
        }
#endif // LS_BLACK_HOLES_SPIN_EVOLUTION

        if (blocknr == IO_GRADU)
        {
            return 0;
        }

        return 1;
    }
};

#endif // IO_MATRIX_HPP
