/**
 * @file
 *
 * This file is part of the developer version of OpenGadget3 and contains
 * the license conditions for its usage.
 *
 * @brief Classes for the computation of different analytic potentials and sampling random velocities from an NFW halo
 * using the eddingtion inversion.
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

#ifndef ANALYTIC_POTENTIALS_HPP
#define ANALYTIC_POTENTIALS_HPP

#include "../CodeBase/precision.hpp"
#include <omp.h>
#include <random>

/**
 * @brief Class to sample random velocities from an NFW halo using the eddingtion inversion.
 *
 * This class samples 3d velocities as a function of radius for an NFW halo.
 */
class EddingtonInversion
{
  public:
    EddingtonInversion(const int NGRIDR_in, const MyAtLeastDouble &rho, const MyAtLeastDouble &r);
    ~EddingtonInversion();
    void init();

    void get_vel(MyFloat (&Vel)[3], const MyAtLeastDouble r);

    MyAtLeastDouble rho(const MyAtLeastDouble r) const;

  private:
    const double &halo_rho_s, &halo_r_s;
    double rinner;

    double *Gridr;
    double *logr;
    double *logPot;
    double *fE;

    const int NGRIDR;
    const double FACTORINNER;
    const double FACTOROUTER;
    const double TOLLININT;

    void grid();
    void pot();
    void fe();
    int locate(int n, const double grid[], const double x) const;
    double lininterpolation(int n, const double gridx[], const double gridy[], const double x) const;
    double Potential(const double r) const;

    double trapez(const double k, const int n) const;
    double integral(const double j) const;

    double E_distribution(const double r);
    double tau(const double r) const;
    double eta(const double r) const;
    double detadr(const double r) const;

    double drhodr(const double r) const;
    double d2rhodr2(const double r) const;

    double d2rhodPhi2(const double r) const;

    double NFW_M(const double r) const;

    double vescape(const double r) const;
    double rand01();
    double f1(const double E) const;
    double f2(const double r) const;

    unsigned int seed;

    std::mt19937 generator;

    std::normal_distribution<MyFloat> random_vel;

    omp_lock_t lock_generator; // OMP lock for the random number generator
};

/**
 * @brief Class containing functions for the computation of different analytic potentials.
 *
 * This class calculates and applies accelerations due to various components of an analytic potential.
 */
extern class ANALYTIC_POTENTIAL final
{
  public:
    ANALYTIC_POTENTIAL();
    ~ANALYTIC_POTENTIAL();
    void init();

    void apply_accelerations() const;

    void get_vel(MyFloat (&Vel)[3], const MyAtLeastDouble r);
    MyAtLeastDouble rho(const MyAtLeastDouble r) const;

  private:
    const int &do_halo, &do_bulge, &do_thick_disk, &do_thin_disk, &do_disk1, &do_disk2;
    const double &halo_rho_s, &halo_r_s;
    const double &bulge_M_h, &bulge_a_h;
    const double &thick_disk_M_d, &thick_disk_a_d, &thick_disk_b_d;
    const double &thin_disk_M_d, &thin_disk_a_d, &thin_disk_b_d;
    const double &disk1_M_d, &disk1_a_d, &disk1_b_d;
    const double &disk2_M_d, &disk2_a_d, &disk2_b_d;
    EddingtonInversion SampleVelocity;

    /**
     * @brief Applies the acceleration due to an NFW profile.
     *
     * @param rho_s Scale density of the NFW profile.
     * @param r_s Scale radius of the NFW profile.
     */
    void apply_nfw(const MyAtLeastDouble rho_s, const MyAtLeastDouble r_s) const;

    /**
     * @brief Applies the acceleration due to a Hernquist profile.
     *
     * @param M_h Total mass of the Hernquist profile.
     * @param a_h Scale radius of the Hernquist profile.
     */
    void apply_hern(const MyAtLeastDouble M_h, const MyAtLeastDouble a_h) const;

    /**
     * @brief Applies the acceleration due to a disk component.
     *
     * @param M_d Total mass of the disk.
     * @param a_d Scale radius along the disk's major axis.
     * @param b_d Scale radius along the disk's minor axis.
     */
    void apply_disk(const MyAtLeastDouble M_d, const MyAtLeastDouble a_d, const MyAtLeastDouble b_d) const;
} analytic_potentials;

#endif // ANALYTIC_POTENTIALS_HPP
