/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief This file contains the black hole related functions and structures.
 *
 * @author OpenGadget3-development team, led by Volker Springel and Klaus Dolag.
 *
 * @copyright Copyright (c) 2024, Volker Springel, Klaus Dolag, and all contributing authors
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
 */

#ifndef BLACKHOLES_BEGRUN_HPP
#define BLACKHOLES_BEGRUN_HPP

#include "blackhole.hpp"
/**
 * @brief Checks and reports the settings and configuration for black hole features.
 *
 * This function validates and reports on the configuration of black hole-related settings. It performs a series
 * of checks to ensure that the black hole model settings are consistent and valid based on the compile-time
 * options and the runtime parameters.
 */
void check_and_report_settings_for_blackhole()
{
#ifndef BLACK_HOLES
    ENDRUN_IF(All.BlackHolesOn != 0,
              "Blackholes switched on in param file but BLACK_HOLES was not set at compile time");
#else // BLACK_HOLES
    // Check if On/Off settings are correct
    if (All.BlackHolesOn == 0)
    {
        VERBOSE(0, "BH: Blackhole model is available, but switched off\n");
    }
    else
    {
        if (All.BlackHolesOn == 1)
        {
            VERBOSE_ALL(2, "BH: Blackhole model is activated");
        }
        else
        {
            ENDRUN("BH: Blackhole model is available, therefore BlackHolesOn has to be 0/1 !");
        }
        // Check if other needed modules are acailable
#ifndef FOF
        VERBOSE(0, "BH: WARNING: FOF was not set at compile time, therefore no new black holes will be seeded ! ");
#endif // FOF
#ifndef EVALPOTENTIAL
        ENDRUN_IF(All.BlackHoleRepositioningOn == 1,
                  "BH: Repositioning is switched on but needs EVALPOTENTIAL to be set at compiletime !");
        ENDRUN_IF(All.BlackHoleSeedStarMassFraction > 0, "BH: Seeding on Stars implies to seed on minimum binding "
                                                         "energy and  needs EVALPOTENTIAL to be set at compiletime !");
#endif // EVALPOTENTIAL

        // Check validity of On/Off switches
        ENDRUN_IF(All.BlackHoleSwallowGasOn < 0 || All.BlackHoleSwallowGasOn > 2,
                  "BH: BlackHoleSwallowGasOn has to be 0/1/2 !");
        ENDRUN_IF(All.BlackHoleDetails < 0 || All.BlackHoleDetails > 3, "BH: BlackHoleDetails has to be 0,1,2 or 3 !");
        ENDRUN_IF(All.BlackHoleRepositioningOn < 0 || All.BlackHoleRepositioningOn > 1,
                  "BH: BlackHoleRepositioningOn has to be 0/1 !");
        ENDRUN_IF(All.BlackHoleHotColdAccretionOn < -1 || All.BlackHoleHotColdAccretionOn > 1,
                  "BH: BlackHoleHotColdAccretionOn has to be -1/0/1 !");
        ENDRUN_IF(All.BlackHoleVelocityInBondiOn < 0 || All.BlackHoleVelocityInBondiOn > 1,
                  "BH: BlackHoleVelocityInBondiOn has to be 0/1 !");
        ENDRUN_IF(All.BlackHoleVariableAccretionFactorOn < 0 || All.BlackHoleVariableAccretionFactorOn > 1,
                  "BH: BlackHoleVariableAccretionFactorOn has to be 0/1 !");
        ENDRUN_IF(All.BlackHoleRadiativeEfficiencyTreatment < 0 || All.BlackHoleRadiativeEfficiencyTreatment > 3,
                  "BH: BlackHoleRadiativeEfficiencyTreatment has to be 0, 1, 2 or 3 !");
        ENDRUN_IF(All.BlackHoleLimitFeedbackOn < 0 || All.BlackHoleLimitFeedbackOn > 3,
                  "BH: BlackHoleLimitFeedbackOn has to be 0/1/2/3 !");
        ENDRUN_IF(All.BlackHoleFrictionForceOn < 0 || All.BlackHoleFrictionForceOn > 2,
                  "BH: BlackHoleFrictionForceOn has to be 0/1/2 !");
#ifdef LB_PRESSURE_DEPENDENT_ACCRETION
        ENDRUN_IF((All.BlackHoleLimitFeedbackOn & 2) != 2,
                  "BH: LB_PRESSURE_DEPENDENT_ACCRETION is defined, but BlackHoleLimitFeedbackOn is 0 or 1 !");
#else // LB_PRESSURE_DEPENDENT_ACCRETION
        ENDRUN_IF((All.BlackHoleLimitFeedbackOn & 2) == 2,
                  "BH: BlackHoleLimitFeedbackOn implies pressure dependent limiter for accretion, but "
                  "LB_PRESSURE_DEPENDENT_ACCRETION is not defined!");
#endif // LB_PRESSURE_DEPENDENT_ACCRETION

        if (All.BlackHoleRadiativeEfficiencyTreatment == 2 && All.BlackHoleRadioModeTreshold != 0.05)
        {
            if (EXPERT_LEVEL == 0)
            {
                ENDRUN("BH: The outflow model in Steinborn+15 assumes BlackHoleRadioModeTreshold = 0.05. "
                       "Please note that the BlackHoleRadioModeTreshold will be ignored.");
            }
            else
            {
                VERBOSE(0, "BH: WARNING: BlackHoleRadioModeTreshold will be ignored as the outflow model in "
                           "Steinborn+15 is using 0.05 in "
                           "any case!");
            }
        }

        // Warning for expert modules:
        if (All.BlackHoleFrictionForceOn == 0)
        {
            VERBOSE(0, "BH: WARNING: FrictionForce is turned off, check results carefully and use on own risk! ");
        }

        if (All.BlackHoleRepositioningOn == 1)
        {
            VERBOSE(0, "BH: WARNING: you are using BH Repositioning, which is an expert module, check results "
                       "carefully and use "
                       "on own risc ! ");
        }

        VERBOSE_IF(All.BlackHoleVariableAccretionFactorOn == 1, 0,
                   "BH: WARNING: using VariableAccretionFactor, check results carefully "
                   "and use on own risc ! ");

        if (All.BlackHoleThermalFeedbackOn == 0 && All.BlackHoleKineticFeedbackOn == 0)
        {
#ifndef MV_GM_AGNMUPPI
            if (EXPERT_LEVEL == 0)
            {
                ENDRUN("BH: You are running with black holes but without any feedback, please switch to EXPERT_LEVEL "
                       ">= 1 !");
            }
            else
            {
                VERBOSE(0,
                        "BH: WARNING: You are running with black holes but without any feedback, use on own risc ! ");
            }
#endif // MV_GM_AGNMUPPI
        }

        // General warnings for expert modules:
        VERBOSE_IF(All.BlackHoleDetails >= 1, 0,
                   "BH: WARNING: Details are written by every CPU which can lead to file system problems for "
                   "very large number of MPI ranks ! ");
        VERBOSE_IF(All.BlackHoleVelocityInBondiOn == 0, 0,
                   "BH: WARNING: Not using VelocityInBondi is not recommended ! ");
        VERBOSE_IF(All.BlackHoleVelocityInBondiOn == 0, 0,
                   "BH: WARNING: Not using VelocityInBondi is not recommended ! ");
        VERBOSE_IF(All.BlackHoleIgnoreMomentum == 0 && All.BlackHoleRepositioningOn == 0, 0,
                   "BH: WARNING: accounting for Momentum and not Repositioning is not recommended !");
    }
#endif // BLACK_HOLES
}

/**
 * @brief Reports credits and references related to black hole treatments and configurations.
 *
 * This function outputs information and credits regarding the black hole treatment settings if black hole features
 * are enabled. It provides messages indicating which black hole-related models or
 * methods are currently in use, along with appropriate references for each setting.
 */
void report_credits_for_blackhole()
{
#ifdef BLACK_HOLES
    // Check if On/Off settings are correct
    VERBOSE_IF(All.BlackHolesOn == 1, 0,
               "##  BH: Black hole treatment is activated (refer to Springel et al. 2005, MNRAS, 361, "
               "776, https://ui.adsabs.harvard.edu/abs/2005MNRAS.361..776S/abstract)");

    // Give credits:
    VERBOSE_IF(All.BlackHoleFrictionForceOn == 1 || All.BlackHoleFrictionForceOn == 2, 0,
               "##  BH: Explicitly using dynamical friction force (refer to Damiano et al 2024, 2025, submitted to "
               "A&A, https://ui.adsabs.harvard.edu/abs/2024arXiv240312600D/abstract)");
    VERBOSE_IF(All.BlackHoleRepositioningOn == 0, 0,
               "##  BH: No pinning of the black hole tracers (refer to Hirschmann et al. 2014, MNRAS, 442, "
               "2304, https://ui.adsabs.harvard.edu/abs/2014MNRAS.442.2304H/abstract");
    VERBOSE_IF(All.BlackHoleRepositioningOn == 0, 0,
               "##  BH:                                       and Damiano et al 2024, submitted to A&A, "
               "https://ui.adsabs.harvard.edu/abs/2024arXiv240312600D/abstract)");
    VERBOSE_IF(All.BlackHoleRadiativeEfficiencyTreatment == 1 || All.BlackHoleRadiativeEfficiencyTreatment == 2, 0,
               "##  BH: Using mass and accreation dependent efficiencies (refer to Steinborn et al 2015, MNRAS, "
               "448, 1504, https://ui.adsabs.harvard.edu/abs/2015MNRAS.448.1504S/abstract)");
    VERBOSE_IF(All.BlackHoleRadiativeEfficiencyTreatment == 3, 0,
               "##  BH: Using mass and accreation dependent efficiencies (refer to Sala et al 2024, A&A, 685, "
               "92 https://ui.adsabs.harvard.edu/abs/2024A&A...685A..92S/abstract)");
    VERBOSE_IF(All.BlackHoleSeedStarMassFraction > 0, 0,
               "##  BH: Seeding black holes in stellar bodies (refer to Hirschmann et al. 2014, MNRAS, 442, "
               "2304, https://ui.adsabs.harvard.edu/abs/2014MNRAS.442.2304H/abstract)");
    VERBOSE_IF(All.BlackHoleHotColdAccretionOn == 1, 0,
               "##  BH: Using hot and cold gas for distinguished accreation chanels (refer to Steinborn et al "
               "2015, MNRAS, 448, 1504, https://ui.adsabs.harvard.edu/abs/2015MNRAS.448.1504S/abstract)");
    VERBOSE_IF(All.BlackHoleRadiativeEfficiencyTreatment == 2, 0,
               "##  BH: Using outflow efficiencies fit from observations (refer to Steinborn et al 2015, MNRAS, "
               "448, 1504, https://ui.adsabs.harvard.edu/abs/2015MNRAS.448.1504S/abstract)");
    VERBOSE_IF((All.BlackHoleLimitFeedbackOn & 2) == 2, 0,
               "##  BH: Applying preasure limiter for AGN feedback (refer to Vogelsberger et al. 2014, MNRAS, "
               "444, 1518, https://ui.adsabs.harvard.edu/abs/2014MNRAS.444.1518V/abstract)");
    VERBOSE_IF(All.BlackHoleRadioModeFeedbackBoost > 1, 0,
               "##  BH: Using radio mode feedback boost (refer to Fabjan et 2010, MNRAS, 401, 1670, "
               "https://ui.adsabs.harvard.edu/abs/2010MNRAS.401.1670F)");
    VERBOSE_IF(All.BlackHoleVariableAccretionFactorOn == 1, 0,
               "##  BH: Using resolution dependent bost factot for accreation (refer to Booth & Schaye 2013, "
               "NatSR, 1738, https://ui.adsabs.harvard.edu/abs/2014MNRAS.444.1518V/abstract)");
#endif // BLACK_HOLES
}

/**
 * @brief Updates the global parameters related to black holes based on the given input.
 *
 * This function checks for changes in black hole-related parameters between the current global
 * data (`All`) and the new global data (`all`). It logs any changes and updates the global
 * parameters if necessary. Some changes are subject to expert level
 * restrictions. If any parameter changes are detected, they are logged to the provided log file.
 *
 * @param All Pointer to the current global data structure containing the existing parameters.
 * @param all Pointer to the new global data structure containing the updated parameters.
 * @param logfile Pointer to the file pointer where the changes will be logged.
 */
void change_param_values_blackhole(struct global_data_all_processes *All, struct global_data_all_processes *all,
                                   FILE **logfile)
{
    VERBOSE(2, "BH: Checking parameter changes ... ");

    // Very dangerous changes
    if (All->BlackHolesOn != all->BlackHolesOn)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHolesOn changed from %d to %d \n", All->Time, All->BlackHolesOn,
                    all->BlackHolesOn);
            ENDRUN_IF(EXPERT_LEVEL <= 2, " changing BlackHolesOn is not at all recomended, needs EXPERT_LEVEL >= 3\n");
            All->BlackHolesOn = all->BlackHolesOn;
        }
    }

#ifdef BLACK_HOLES

    // Changing parfameters of models
    if (All->BlackHoleMaxAccretionRadius != all->BlackHoleMaxAccretionRadius)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleMaxAccretionRadius changed from %f to %f \n", All->Time,
                    All->BlackHoleMaxAccretionRadius, all->BlackHoleMaxAccretionRadius);
        }
        All->BlackHoleMaxAccretionRadius = all->BlackHoleMaxAccretionRadius;
    }

    if (All->BlackHoleRadiativeEfficiency != all->BlackHoleRadiativeEfficiency)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleRadiativeEfficiency changed from %f to %f \n", All->Time,
                    All->BlackHoleRadiativeEfficiency, all->BlackHoleRadiativeEfficiency);
        }
        All->BlackHoleRadiativeEfficiency = all->BlackHoleRadiativeEfficiency;
    }

    if (All->BlackHoleMergeCsndFrac != all->BlackHoleMergeCsndFrac)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleMergeCsndFrac changed from %f to %f \n", All->Time,
                    All->BlackHoleMergeCsndFrac, all->BlackHoleMergeCsndFrac);
        }
        All->BlackHoleMergeCsndFrac = all->BlackHoleMergeCsndFrac;
    }

    if (All->BlackHoleMergeDistFrac != all->BlackHoleMergeDistFrac)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleMergeDistFrac changed from %f to %f \n", All->Time,
                    All->BlackHoleMergeDistFrac, all->BlackHoleMergeDistFrac);
        }
        All->BlackHoleMergeDistFrac = all->BlackHoleMergeDistFrac;
    }

    if (All->BlackHoleMergeBindingFrac != all->BlackHoleMergeBindingFrac)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleMergeBindingFrac changed from %f to %f \n", All->Time,
                    All->BlackHoleMergeBindingFrac, all->BlackHoleMergeBindingFrac);
        }
        All->BlackHoleMergeBindingFrac = all->BlackHoleMergeBindingFrac;
    }

    // Changing between models, potentially dangerous
    if (All->BlackHoleFrictionForceOn != all->BlackHoleFrictionForceOn)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleFrictionForceOn changed from %d to %d \n", All->Time,
                    All->BlackHoleFrictionForceOn, all->BlackHoleFrictionForceOn);
        }
        ENDRUN_IF(EXPERT_LEVEL <= 1, " changing BlackHoleFrictionForceOn is not recomended, needs EXPERT_LEVEL >= 2 ");
        All->BlackHoleFrictionForceOn = all->BlackHoleFrictionForceOn;
    }

    if (All->BlackHoleFrictionForceOn != all->BlackHoleFrictionForceOn)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleFrictionForceOn changed from %d to %d \n", All->Time,
                    All->BlackHoleFrictionForceOn, all->BlackHoleFrictionForceOn);
        }
        ENDRUN_IF(EXPERT_LEVEL <= 1, " changing BlackHoleFrictionForceOn is not recomended, needs EXPERT_LEVEL >= 2 ");
        All->BlackHoleFrictionForceOn = all->BlackHoleFrictionForceOn;
    }

    if (All->BlackHoleSeedStarMassFraction != all->BlackHoleSeedStarMassFraction)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleSeedStarMassFractio changed from %f to %f \n", All->Time,
                    All->BlackHoleSeedStarMassFraction, all->BlackHoleSeedStarMassFraction);
        }
        if (All->BlackHoleSeedStarMassFraction == 0 || all->BlackHoleSeedStarMassFraction == 0)
        {
            ENDRUN_IF(EXPERT_LEVEL <= 1, " changing seedin mechanism is not recomended, needs EXPERT_LEVEL >= 2 ");
            All->BlackHoleSeedStarMassFraction = all->BlackHoleSeedStarMassFraction;
        }
    }

    if (All->BlackHoleSeedDMFraction != all->BlackHoleSeedDMFraction)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleSeedDMFraction changed from %f to %f \n", All->Time,
                    All->BlackHoleSeedDMFraction, all->BlackHoleSeedDMFraction);
        }
        if (All->BlackHoleSeedStarMassFraction > 0)
        {
            ENDRUN_IF(EXPERT_LEVEL <= 1,
                      " changing parameters of seeding mechanism is not recomended, needs EXPERT_LEVEL >= 2 ");
        }
        if (All->BlackHoleSeedStarMassFraction == 0)
        {
            ENDRUN_IF(EXPERT_LEVEL <= 1, " changing parameters of seeding mechanism while switched off is meaningless, "
                                         "needs EXPERT_LEVEL >= 2 ");
            All->BlackHoleSeedDMFraction = all->BlackHoleSeedDMFraction;
        }
    }

    if (All->BlackHoleSeedGasFraction != all->BlackHoleSeedGasFraction)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleSeedGasFraction changed from %f to %f \n", All->Time,
                    All->BlackHoleSeedGasFraction, all->BlackHoleSeedGasFraction);
        }
        if (All->BlackHoleSeedStarMassFraction > 0)
        {
            ENDRUN_IF(EXPERT_LEVEL <= 1,
                      " changing parameters of seeding mechanism is not recomended, needs EXPERT_LEVEL >= 2 ");
        }
        if (All->BlackHoleSeedStarMassFraction == 0)
        {
            ENDRUN_IF(EXPERT_LEVEL <= 1, " changing parameters of seeding mechanism while switched off is meaningless, "
                                         "needs EXPERT_LEVEL >= 2 ");
        }
        All->BlackHoleSeedGasFraction = all->BlackHoleSeedGasFraction;
    }

    if (All->BlackHoleRepositioningOn != all->BlackHoleRepositioningOn)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleFrictionForceOn changed from %d to %d \n", All->Time,
                    All->BlackHoleRepositioningOn, all->BlackHoleRepositioningOn);
        }
        ENDRUN_IF(EXPERT_LEVEL <= 1, " changing BlackHoleRepositioningOn is not recomended, needs EXPERT_LEVEL >= 2 ");
        All->BlackHoleRepositioningOn = all->BlackHoleRepositioningOn;
    }

    if (All->BlackHoleHotColdAccretionOn != all->BlackHoleHotColdAccretionOn)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleHotColdAccretionOn changed from %d to %d \n", All->Time,
                    All->BlackHoleHotColdAccretionOn, all->BlackHoleHotColdAccretionOn);
        }
        ENDRUN_IF(EXPERT_LEVEL <= 1,
                  " changing BlackHoleHotColdAccretionOn is not recomended, needs EXPERT_LEVEL >= 2 ");
        All->BlackHoleHotColdAccretionOn = all->BlackHoleHotColdAccretionOn;
    }

    if (All->BlackHoleLimitFeedbackOn != all->BlackHoleLimitFeedbackOn)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleLimitFeedbackOn changed from %d to %d \n", All->Time,
                    All->BlackHoleLimitFeedbackOn, all->BlackHoleLimitFeedbackOn);
        }
        ENDRUN_IF(EXPERT_LEVEL <= 0,
                  " changing BlackHoleLimitFeedbackOn can is not recomended, needs EXPERT_LEVEL >= 1 ");
        All->BlackHoleLimitFeedbackOn = all->BlackHoleLimitFeedbackOn;
    }

    if (All->BlackHoleRadioModeFeedbackBoost != all->BlackHoleRadioModeFeedbackBoost)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleRadioModeFeedbackBoost changed from %f to %f \n", All->Time,
                    All->BlackHoleRadioModeFeedbackBoost, all->BlackHoleRadioModeFeedbackBoost);
        }
        ENDRUN_IF(EXPERT_LEVEL <= 1,
                  " changing BlackHoleRadioModeFeedbackBoost is not recomended, needs EXPERT_LEVEL >= 2 ");
        All->BlackHoleRadioModeFeedbackBoost = all->BlackHoleRadioModeFeedbackBoost;
    }

    if (All->BlackHoleVariableAccretionFactorOn != all->BlackHoleVariableAccretionFactorOn)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleVariableAccretionFactorOn changed from %d to %d \n", All->Time,
                    All->BlackHoleVariableAccretionFactorOn, all->BlackHoleVariableAccretionFactorOn);
        }
        ENDRUN_IF(EXPERT_LEVEL <= 1,
                  " changing BlackHoleVariableAccretionFactorOn is not recomended, needs EXPERT_LEVEL >= 2 ");
        All->BlackHoleVariableAccretionFactorOn = all->BlackHoleVariableAccretionFactorOn;
    }

    if (All->BlackHoleThermalFeedbackOn != all->BlackHoleThermalFeedbackOn)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleThermalFeedbackOn changed from %d to %d \n", All->Time,
                    All->BlackHoleThermalFeedbackOn, all->BlackHoleThermalFeedbackOn);
        }
        ENDRUN_IF(EXPERT_LEVEL <= 0, " changing BlackHoleThermalFeedback is not recomended, needs EXPERT_LEVEL >= 1 ");
        All->BlackHoleThermalFeedbackOn = all->BlackHoleThermalFeedbackOn;
    }

    if (All->BlackHoleKineticFeedbackOn != all->BlackHoleKineticFeedbackOn)
    {
        if (ThisTask == 0)
        {
            fprintf(*logfile, "Time %f: BlackHoleKineticFeedbackOn changed from %d to %d \n", All->Time,
                    All->BlackHoleKineticFeedbackOn, all->BlackHoleKineticFeedbackOn);
        }
        ENDRUN_IF(EXPERT_LEVEL <= 0, " changing BlackHoleKineticFeedback is not recomended, needs EXPERT_LEVEL >= 1 ");
        All->BlackHoleKineticFeedbackOn = all->BlackHoleKineticFeedbackOn;
    }

#endif // BLACK_HOLES
    if (ThisTask == 0)
    {
        fflush(*logfile);
    }
}

/**
 * @brief Generates and writes various black hole model data to output files.
 *
 * This function computes and outputs black hole model data into multiple files based on the
 * specified ranges and binning parameters. It produces the following files:
 *
 * - BH_MODEL_Mbh_Medd_MaxRadEff.txt: Contains columns for black hole mass,
 *   Eddington ratio (Mdot/Eddington), and maximum radiative efficiency.
 * - BH_MODEL_RadEff.txt: Contains columns for black hole mass and radiative efficiency as a function of Eddington
 * ratio.
 * - BH_MODEL_OutflowEff.txt: Contains columns for black hole mass and outflow efficiency as a function of Eddington
 * ratio.
 * - BH_MODEL_TotEff.txt: Contains columns for black hole mass and total efficiency as a function of Eddington ratio.
 * - BH_MODEL_TotFeedEff.txt: Contains columns for black hole mass and total feedback efficiency as a function of
 * Eddington ratio.
 */
void report_internal_model_for_blackhole()
{
#ifdef BLACK_HOLES
    FILE *fmodel;

    int N_BIN_BH_MASS = 20;
    MyAtLeastDouble MIN_BH_MASS = 5.0;
    MyAtLeastDouble MAX_BH_MASS = 9.0;
    int N_BIN_FEDD = 20;
    MyAtLeastDouble MIN_FEDD = -8.0;
    MyAtLeastDouble MAX_FEDD = 1.3;
    if (All.BlackHoleRadiativeEfficiencyTreatment == 3)
    {
        MIN_BH_MASS = 5.0;
        MAX_BH_MASS = 10.0;
        MIN_FEDD = -3.0; // In this model the variable is reinterpreted as mdot, in Log(Msun/yr)
        MAX_FEDD = 2;
    }
    MyFloat frac;
    MyFloat mbh;

    if (!(fmodel = fopen("BH_MODEL_Mbh_Medd_MaxRadEff.txt", "w")))
    {
        ENDRUN("Could not open <BH_MODEL_Medd_Mbh.txt> for writing !");
    }
    fprintf(fmodel, "# Mbh/1e10Msun Medd MaxRadEff\n");
    for (int i = 0; i < N_BIN_BH_MASS; i++)
    {
        frac = (double)i / (N_BIN_BH_MASS - 1);
        mbh = pow(10.0, MIN_BH_MASS + frac * (MAX_BH_MASS - MIN_BH_MASS)) / 1e10;
        MyAtLeastDouble medd = Mdot_Eddington(mbh);
        MyAtLeastDouble MaxRadEff = BlackHoleMaximumRadiativeEfficiency(mbh);
        fprintf(fmodel, "%1.2e %1.2e %1.2e\n", mbh, medd, MaxRadEff);
    }
    fclose(fmodel);

    if (!(fmodel = fopen("BH_MODEL_RadEff.txt", "w")))
    {
        ENDRUN("Could not open <BH_MODEL_RadEff.txt> for writing !");
    }
    (All.BlackHoleRadiativeEfficiencyTreatment == 3) ? fprintf(fmodel, "# Mbh(1e10Msun) mdot(Msun/yr) -> \n")
                                                     : fprintf(fmodel, "# Mbh(1e10Msun) f_edd -> \n");

    fprintf(fmodel, "         ");
    for (int j = 0; j < N_BIN_FEDD; j++)
    {
        frac = (double)j / (N_BIN_FEDD - 1);
        MyFloat fedd = pow(10.0, MIN_FEDD + frac * (MAX_FEDD - MIN_FEDD));
        fprintf(fmodel, "%1.2e ", fedd);
    }
    fprintf(fmodel, "\n");
    for (int i = 0; i < N_BIN_BH_MASS; i++)
    {
        frac = (double)i / (N_BIN_BH_MASS - 1);
        mbh = pow(10.0, MIN_BH_MASS + frac * (MAX_BH_MASS - MIN_BH_MASS)) / 1e10;
        fprintf(fmodel, "%1.2e ", mbh);
        for (int j = 0; j < N_BIN_FEDD; j++)
        {
            frac = (double)j / (N_BIN_FEDD - 1);
            MyFloat fedd = pow(10.0, MIN_FEDD + frac * (MAX_FEDD - MIN_FEDD));
            if (All.BlackHoleRadiativeEfficiencyTreatment == 3)
                fedd /= (All.UnitMass_in_g / All.UnitTime_in_s / SOLAR_MASS *
                         SEC_PER_YEAR); // convert back Msun/yr in internal units to pass to the function.

            MyAtLeastDouble RadEff = BlackHoleRadiativeEfficiency(fedd, mbh);
            fprintf(fmodel, "%1.2e ", RadEff);
        }
        fprintf(fmodel, "\n");
    }
    fclose(fmodel);

    if (!(fmodel = fopen("BH_MODEL_OutflowEff.txt", "w")))
    {
        ENDRUN("Could not open <BH_MODEL_OutflowEff.txt> for writing !");
    }
    (All.BlackHoleRadiativeEfficiencyTreatment == 3) ? fprintf(fmodel, "# Mbh(1e10Msun) mdot(Msun/yr) -> \n")
                                                     : fprintf(fmodel, "# Mbh(1e10Msun) f_edd -> \n");
    fprintf(fmodel, "         ");
    for (int j = 0; j < N_BIN_FEDD; j++)
    {
        frac = (double)j / (N_BIN_FEDD - 1);
        MyFloat fedd = pow(10.0, MIN_FEDD + frac * (MAX_FEDD - MIN_FEDD));
        fprintf(fmodel, "%1.2e ", fedd);
    }
    fprintf(fmodel, "\n");
    for (int i = 0; i < N_BIN_BH_MASS; i++)
    {
        frac = (double)i / (N_BIN_BH_MASS - 1);
        mbh = pow(10.0, MIN_BH_MASS + frac * (MAX_BH_MASS - MIN_BH_MASS)) / 1e10;
        fprintf(fmodel, "%1.2e ", mbh);
        for (int j = 0; j < N_BIN_FEDD; j++)
        {
            frac = (double)j / (N_BIN_FEDD - 1);
            MyFloat fedd = pow(10.0, MIN_FEDD + frac * (MAX_FEDD - MIN_FEDD));
            if (All.BlackHoleRadiativeEfficiencyTreatment == 3)
                fedd /= (All.UnitMass_in_g / All.UnitTime_in_s / SOLAR_MASS *
                         SEC_PER_YEAR); // convert back Msun/yr in internal units to pass to the function.
            MyAtLeastDouble RadEff = BlackHoleOutflowEfficiency(fedd, mbh);
            fprintf(fmodel, "%1.2e ", RadEff);
        }
        fprintf(fmodel, "\n");
    }
    fclose(fmodel);

    if (!(fmodel = fopen("BH_MODEL_TotEff.txt", "w")))
    {
        ENDRUN("Could not open <BH_MODEL_TotEff.txt> for writing !");
    }
    (All.BlackHoleRadiativeEfficiencyTreatment == 3) ? fprintf(fmodel, "# Mbh(1e10Msun) mdot(Msun/yr) -> \n")
                                                     : fprintf(fmodel, "# Mbh(1e10Msun) f_edd -> \n");
    fprintf(fmodel, "         ");
    for (int j = 0; j < N_BIN_FEDD; j++)
    {
        frac = (double)j / (N_BIN_FEDD - 1);
        MyFloat fedd = pow(10.0, MIN_FEDD + frac * (MAX_FEDD - MIN_FEDD));
        fprintf(fmodel, "%1.2e ", fedd);
    }
    fprintf(fmodel, "\n");
    for (int i = 0; i < N_BIN_BH_MASS; i++)
    {
        frac = (double)i / (N_BIN_BH_MASS - 1);
        mbh = pow(10.0, MIN_BH_MASS + frac * (MAX_BH_MASS - MIN_BH_MASS)) / 1e10;
        fprintf(fmodel, "%1.2e ", mbh);
        for (int j = 0; j < N_BIN_FEDD; j++)
        {
            frac = (double)j / (N_BIN_FEDD - 1);
            MyFloat fedd = pow(10.0, MIN_FEDD + frac * (MAX_FEDD - MIN_FEDD));
            if (All.BlackHoleRadiativeEfficiencyTreatment == 3)
            {
                fedd /= (All.UnitMass_in_g / All.UnitTime_in_s / SOLAR_MASS * SEC_PER_YEAR);
            } // convert back Msun/yr in internal units to pass to the function.
            MyAtLeastDouble RadEff = BlackHoleTotalEfficiency(fedd, mbh);
            fprintf(fmodel, "%1.2e ", RadEff);
        }
        fprintf(fmodel, "\n");
    }
    fclose(fmodel);

    if (!(fmodel = fopen("BH_MODEL_TotFeedEff.txt", "w")))
    {
        ENDRUN("Could not open <BH_MODEL_TotFeedEff.txt> for writing !");
    }
    (All.BlackHoleRadiativeEfficiencyTreatment == 3) ? fprintf(fmodel, "# Mbh mdot -> \n")
                                                     : fprintf(fmodel, "# Mbh f_edd -> \n");
    fprintf(fmodel, "         ");
    for (int j = 0; j < N_BIN_FEDD; j++)
    {
        frac = (double)j / (N_BIN_FEDD - 1);
        MyFloat fedd = pow(10.0, MIN_FEDD + frac * (MAX_FEDD - MIN_FEDD));
        fprintf(fmodel, "%1.2e ", fedd);
    }
    fprintf(fmodel, "\n");
    for (int i = 0; i < N_BIN_BH_MASS; i++)
    {
        frac = (double)i / (N_BIN_BH_MASS - 1);
        mbh = pow(10.0, MIN_BH_MASS + frac * (MAX_BH_MASS - MIN_BH_MASS)) / 1e10;
        fprintf(fmodel, "%1.2e ", mbh);
        for (int j = 0; j < N_BIN_FEDD; j++)
        {
            frac = (double)j / (N_BIN_FEDD - 1);
            MyFloat fedd = pow(10.0, MIN_FEDD + frac * (MAX_FEDD - MIN_FEDD));
            if (All.BlackHoleRadiativeEfficiencyTreatment == 3)
            {
                fedd /= (All.UnitMass_in_g / All.UnitTime_in_s / SOLAR_MASS *
                         SEC_PER_YEAR); // convert back Msun/yr in internal units to pass to the function.
            }

            MyAtLeastDouble RadEff = BlackHoleTotalFeedbackEfficiency(fedd, mbh);
            fprintf(fmodel, "%1.2e ", RadEff);
        }
        fprintf(fmodel, "\n");
    }
    fclose(fmodel);

#endif // BLACK_HOLES
}

#endif // BLACKHOLES_BEGRUN_HPP
