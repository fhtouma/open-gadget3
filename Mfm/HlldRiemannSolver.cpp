/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares member functions of the HlldRiemannSolver class.
 *
 * This file declares member functions for the derived HlldRiemannSolver class based
 * on the parent RiemannSolver class.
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
#include "../CodeBase/verbose.hpp"
#include "RiemannSolver.hpp"

//-------------------------------------------------------------------------------------------------
namespace OpenGadget3
{
/**
 * @brief Compute the numerical fluxes based on the HLLD approximate Riemann solver.
 */
template <int ndim>
bool HlldRiemannSolver<ndim>::ComputeFluxes(
    const bool zeroMassFlux, /**< [in] Compute fluxes in zero-mass flux frame */
    const Vector<ndim, MyAtLeastDouble> &rUnit, /**< [in] Unit vector on face */
    WFluidVector<ndim, MyAtLeastDouble> &Wleft, /**< [in] LHS primitive state */
    WFluidVector<ndim, MyAtLeastDouble> &Wright, /**< [in] RHS primitive state */
    Vector<ndim, MyAtLeastDouble> &vFace, /**< [in] Face velocity vector */
    FluxVector<ndim, MyAtLeastDouble> &flux) const /**< [out] Flux vector */
{
    // Step 1: copying not necessary
    // Compute L/R states

    // correct x-component of magnetic field
    // Gaburov&Nitadori2011
    MyAtLeastDouble Bx = 0.5 * (Wleft.GetBfld()[0] + Wright.GetBfld()[0]);

    // Step 2: Compute L & R wave speeds according to Miyoshi & Kusano, eqn. (67)
    MyAtLeastDouble cfl = eos->FastMagnetosonicSpeed(Wleft.GetDensity(), Wleft.GetSpecificInternalEnergy(gamma),
                                                     Wleft.GetBfld()[0], Wleft.GetBfld()[1], Wleft.GetBfld()[2]);
    MyAtLeastDouble cfr = eos->FastMagnetosonicSpeed(Wright.GetDensity(), Wright.GetSpecificInternalEnergy(gamma),
                                                     Wright.GetBfld()[0], Wright.GetBfld()[1], Wright.GetBfld()[2]);

    MyAtLeastDouble c_eff;
#ifdef DIVBCLEANING_DEDNER
    const MyAtLeastDouble alpha_phi_0 = 0.75;
    // limit the impact of the Bx_phi term, as described by Hopkins&Raives2016 appendix E
#ifdef TWO_WAVESPEED_CLEANING
    // compare Hopkins&Raives2016 Appendix F
    MyAtLeastDouble cL = cfl;
    MyAtLeastDouble cR = cfr;
    MyAtLeastDouble cinv = 1.0 / (cL + cR);
    // Hopkins&Raives2016 equation (F1), limited according (E1-3)
    Bx = cinv * (Wleft.GetBfld()[0] * cL + Wright.GetBfld()[0] * cR);
    MyAtLeastDouble Bx_phi = cinv * (Wleft[iphi] - Wright[iphi]);
#else // TWO_WAVESPEED_CLEANING
    c_eff = std::max(cfl, cfr) + std::max(0.0, Wleft.GetVelocity()[0] - Wright.GetVelocity()[0]);
    // Bx has already been set above
    MyAtLeastDouble Bx_phi = 0.5 * (Wleft[iphi] - Wright[iphi]) / c_eff;
#endif // TWO_WAVESPEED_CLEANING
    MyAtLeastDouble Bx_phi_abs = std::abs(Bx_phi);
    MyAtLeastDouble Bx_abs_alpha = alpha_phi_0 * std::abs(Bx);

    // Hopkins&Raives2016 equation (E3)
    MyAtLeastDouble alpha_phi_ij = 1.0;
    if (Bx_phi_abs > Bx_abs_alpha)
    {
        alpha_phi_ij = Bx_abs_alpha / Bx_phi_abs;
    }
    // Hopkins&Raives2016 equation (E1)
    Bx += alpha_phi_ij * Bx_phi;

#ifdef TWO_WAVESPEED_CLEANING
    // Hopkins&Raives2016 equation (F2), split according to (E2)
    MyAtLeastDouble phi_bar_db = alpha_phi_ij * cinv * cL * cR * (Wleft.GetBfld()[0] - Wright.GetBfld()[0]);
    MyAtLeastDouble phi = alpha_phi_ij * cinv * (cL * Wright[iphi] + cR * Wleft[iphi]);
#else // TWO_WAVESPEED_CLEANING
    // Hopkins&Raives2016 equation (E2)
    MyAtLeastDouble phi_bar_db = alpha_phi_ij * 0.5 * c_eff * (Wleft.GetBfld()[0] - Wright.GetBfld()[0]);
    MyAtLeastDouble phi = 0.5 * alpha_phi_ij * (Wright[iphi] + Wleft[iphi]);
#endif // TWO_WAVESPEED_CLEANING

    // store information of phi_0 in Wleft/right[iphi] (compare Hopkins&Raives eqation (E5))
    Wleft[iphi] = phi;
    Wright[iphi] = phi;
#endif // DIVBCLEANING_DEDNER

    Wleft.GetBfld()[0] = Bx;
    Wright.GetBfld()[0] = Bx;

    // re-compute speed with corrected x magnetic field
    cfl = eos->FastMagnetosonicSpeed(Wleft.GetDensity(), Wleft.GetSpecificInternalEnergy(gamma), Wleft.GetBfld()[0],
                                     Wleft.GetBfld()[1], Wleft.GetBfld()[2]);
    cfr = eos->FastMagnetosonicSpeed(Wright.GetDensity(), Wright.GetSpecificInternalEnergy(gamma), Wright.GetBfld()[0],
                                     Wright.GetBfld()[2], Wright.GetBfld()[2]);
    c_eff = std::max(cfl, cfr);
    cfl = cfr = c_eff;

    // Left-travelling wave speed of star region
    MyAtLeastDouble Sleft_fast = std::min(Wleft.GetVelocity()[0] - cfl, Wright.GetVelocity()[0] - cfr);
    // Right-travelling wave speed of star region
    MyAtLeastDouble Sright_fast = std::max(Wleft.GetVelocity()[0] + cfl, Wright.GetVelocity()[0] + cfr);

    MyAtLeastDouble pbl = 0.0, pbr = 0.0; // magnetic pressure
    for (int i = 0; i < 3; i++)
    {
        pbl += Wleft.GetBfld()[i] * Wleft.GetBfld()[i];
        pbr += Wright.GetBfld()[i] * Wright.GetBfld()[i];
    }
    pbl *= 0.5;
    pbr *= 0.5;
    MyAtLeastDouble ptl = Wleft.GetPressure() + pbl; // total pressure
    MyAtLeastDouble ptr = Wright.GetPressure() + pbr;

    // Compute middle and Alfven wave speeds
    MyAtLeastDouble sdl = Sleft_fast - Wleft.GetVelocity()[0];
    MyAtLeastDouble sdr = Sright_fast - Wright.GetVelocity()[0];

    // U FluidVector
    UFluidVector<ndim, MyAtLeastDouble> Uleft(Wleft, gamma);
    UFluidVector<ndim, MyAtLeastDouble> Uright(Wright, gamma);

    // S_M: eqn (38) of Miyoshi & Kusano
    // (KGF): group ptl, ptr terms for floating-point associativity symmetry
    MyAtLeastDouble Sstar = (sdr * Uright.GetMomentumDensity()[0] - sdl * Uleft.GetMomentumDensity()[0] + (ptl - ptr)) /
                            (sdr * Uright.GetDensity() - sdl * Uleft.GetDensity());
    // now that we know the speed of the contact discontinuity, move into frame of star velocity
    if (!std::isfinite(Sstar))
    {
        VERBOSE_ALL(0, "(2)SDL: %g   Uleft: %g  SDR: %g Uright: %g", sdl, Uleft.GetDensity(), sdr, Uright.GetDensity());
    }
    // if (zeroMassFlux)
    // {
    //     Wleft.GetVelocity()[0] -= Sstar;
    //     Wright.GetVelocity()[0] -= Sstar;
    //     vFace += Sstar * rUnit;
    //     // correct wave speed estimates
    //     Sleft_fast -= Sstar;
    //     Sright_fast -= Sstar;
    //     Sstar = 0;
    //     // intermediate states will be calculated in correct frame
    //     Uleft = UFluidVector<ndim>(Wleft, gamma);
    //     Uright = UFluidVector<ndim>(Wright, gamma);
    // }

    MyAtLeastDouble sdml = Sleft_fast - Sstar;
    MyAtLeastDouble sdmr = Sright_fast - Sstar;
    MyAtLeastDouble sdml_inv = 1.0 / sdml;
    MyAtLeastDouble sdmr_inv = 1.0 / sdmr;
    if (!std::isfinite(sdml_inv) || !std::isfinite(sdmr_inv))
    {
        VERBOSE_ALL(0, "(3)SDL: %g   Uleft: %g  SDR: %g Uright: %g", sdl, Uleft.GetDensity(), sdr, Uright.GetDensity());
    }

    // eqn (43) of Miyoshi & Kusano
    UFluidVector<ndim, MyAtLeastDouble> Uleft_st;
    Uleft_st.GetDensity() = Uleft.GetDensity() * sdl * sdml_inv;
    UFluidVector<ndim, MyAtLeastDouble> Uright_st;
    Uright_st.GetDensity() = Uright.GetDensity() * sdr * sdmr_inv;
    MyAtLeastDouble ulst_d_inv = 1.0 / Uleft_st.GetDensity();
    MyAtLeastDouble urst_d_inv = 1.0 / Uright_st.GetDensity();
    MyAtLeastDouble sqrtdl = std::sqrt(Uleft_st.GetDensity());
    MyAtLeastDouble sqrtdr = std::sqrt(Uright_st.GetDensity());

    MyAtLeastDouble Sleft_slow = Sstar - std::abs(Bx) / sqrtdl;
    MyAtLeastDouble Sright_slow = Sstar + std::abs(Bx) / sqrtdr;

    // Compute intermediate states
    // eqn (23) explicitly becomes eq (41) of Miyoshi & Kusano
    // TODO(felker): place an assertion that ptstl==ptstr
    MyAtLeastDouble ptstl = ptl + Uleft.GetDensity() * sdl * (Sstar - Wleft.GetVelocity()[0]);
    MyAtLeastDouble ptstr = ptr + Uright.GetDensity() * sdr * (Sstar - Wright.GetVelocity()[0]);
    // todo: alternative equations in athena
    MyAtLeastDouble ptst = 0.5 * (ptstr + ptstl); // total pressure (star state)

    // ul* - eqn (39) of M&K
    Uleft_st.GetMomentumDensity()[0] = Uleft_st.GetDensity() * Sstar;

    Uleft_st.GetBfld()[0] = Bx;

    if (std::abs(Uleft.GetDensity() * sdl * sdml - Bx * Bx) < 1e-30 * ptst)
    {
        // degenerate case
        Uleft_st.GetMomentumDensity()[1] = Uleft_st.GetDensity() * Wleft.GetVelocity()[1];
        Uleft_st.GetMomentumDensity()[2] = Uleft_st.GetDensity() * Wleft.GetVelocity()[2];

        Uleft_st.GetBfld()[1] = Uleft.GetBfld()[1];
        Uleft_st.GetBfld()[2] = Uleft.GetBfld()[2];
    }
    else
    {
        // eqns. (44) and (46) of M&K
        MyAtLeastDouble tmp = Bx * (sdl - sdml) / (Uleft.GetDensity() * sdl * sdml - Bx * Bx);
        if (!std::isfinite(tmp))
        {
            VERBOSE_ALL(0, "(4)SDL: %g   Uleft: %g  SDR: %g Uright: %g  Bx %g", sdl, Uleft.GetDensity(), sdr,
                        Uright.GetDensity(), Bx);
        }
        Uleft_st.GetMomentumDensity()[1] = Uleft_st.GetDensity() * (Wleft.GetVelocity()[1] - Uleft.GetBfld()[1] * tmp);
        Uleft_st.GetMomentumDensity()[2] = Uleft_st.GetDensity() * (Wleft.GetVelocity()[2] - Uleft.GetBfld()[2] * tmp);

        // eqns. (45) and (47) of M&K
        tmp = (Uleft.GetDensity() * sdl * sdl - Bx * Bx) / (Uleft.GetDensity() * sdl * sdml - Bx * Bx);
        if (!std::isfinite(tmp))
        {
            VERBOSE_ALL(0, "(5)SDL: %g   Uleft: %g  SDR: %g Uright: %g  Bx: %g", sdl, Uleft.GetDensity(), sdr,
                        Uright.GetDensity(), Bx);
        }
        Uleft_st.GetBfld()[1] = Uleft.GetBfld()[1] * tmp;
        Uleft_st.GetBfld()[2] = Uleft.GetBfld()[2] * tmp;
    }
    // v_i* dot B_i*
    // (KGF): group transverse momenta terms for floating-point associativity symmetry
    MyAtLeastDouble vbstl =
        (Uleft_st.GetMomentumDensity()[0] * Bx + (Uleft_st.GetMomentumDensity()[1] * Uleft_st.GetBfld()[1] +
                                                  Uleft_st.GetMomentumDensity()[2] * Uleft_st.GetBfld()[2])) *
        ulst_d_inv;
    // eqn (48) of M&K
    // (KGF): group transverse by, bz terms for floating-point associativity symmetry
    Uleft_st.GetEnergyDensity() =
        (sdl * Uleft[ipress] - ptl * Wleft.GetVelocity()[0] + ptst * Sstar +
         Bx * (Wleft.GetVelocity()[0] * Bx +
               (Wleft.GetVelocity()[1] * Uleft.GetBfld()[1] + Wleft.GetVelocity()[1] * Uleft.GetBfld()[2]) - vbstl)) *
        sdml_inv;

    // ur* - eqn (39) of M&K
    Uright_st.GetMomentumDensity()[0] = Uright.GetDensity() * Sstar;

    Uright_st.GetBfld()[0] = Bx;

    if (std::abs(Uright.GetDensity() * sdr * sdmr - Bx * Bx) < 1e-30 * ptst)
    {
        // degenerate case
        Uright_st.GetMomentumDensity()[1] = Uright_st.GetDensity() * Wright.GetVelocity()[1];
        Uright_st.GetMomentumDensity()[2] = Uright_st.GetDensity() * Wright.GetVelocity()[2];

        Uright_st.GetBfld()[1] = Uright.GetBfld()[1];
        Uright_st.GetBfld()[2] = Uright.GetBfld()[2];
    }
    else
    {
        // eqns. (44) and (46) of M&K
        MyAtLeastDouble tmp = Bx * (sdr - sdmr) / (Uright.GetDensity() * sdr * sdmr - Bx * Bx);
        if (!std::isfinite(tmp))
        {
            VERBOSE_ALL(0, "(6)SDL: %g   Uleft: %g  SDR: %g Uright: %g  Bx: %g", sdl, Uleft.GetDensity(), sdr,
                        Uright.GetDensity(), Bx);
        }
        Uright_st.GetMomentumDensity()[1] =
            Uright_st.GetDensity() * (Wright.GetVelocity()[1] - Uright.GetBfld()[1] * tmp);
        Uright_st.GetMomentumDensity()[2] =
            Uright_st.GetDensity() * (Wright.GetVelocity()[2] - Uright.GetBfld()[2] * tmp);

        // eqns. (45) and (47) of M&K
        tmp = (Uright.GetDensity() * sdr * sdr - Bx * Bx) / (Uright.GetDensity() * sdr * sdmr - Bx * Bx);
        if (!std::isfinite(tmp))
        {
            VERBOSE_ALL(0, "(7)SDL: %g   Uleft: %g  SDR: %g Uright: %g  Bx: %g", sdl, Uleft.GetDensity(), sdr,
                        Uright.GetDensity(), Bx);
        }
        Uright_st.GetBfld()[1] = Uright.GetBfld()[1] * tmp;
        Uright_st.GetBfld()[2] = Uright.GetBfld()[2] * tmp;
    }
    // v_i* dot B_i*
    // (KGF): group transverse momenta terms for floating-point associativity symmetry
    MyAtLeastDouble vbstr =
        (Uright_st.GetMomentumDensity()[0] * Bx + (Uright_st.GetMomentumDensity()[1] * Uright_st.GetBfld()[1] +
                                                   Uright_st.GetMomentumDensity()[2] * Uright_st.GetBfld()[2])) *
        urst_d_inv;
    // eqn (48) of M&K
    // (KGF): group transverse by, bz terms for floating-point associativity symmetry
    Uright_st.GetEnergyDensity() =
        (sdr * Uright.GetEnergyDensity() - ptr * Wright.GetVelocity()[0] + ptst * Sstar +
         Bx * (Wright.GetVelocity()[0] * Bx +
               (Wright.GetVelocity()[1] * Uright.GetBfld()[1] + Wright.GetVelocity()[2] * Uright.GetBfld()[2]) -
               vbstr)) *
        sdmr_inv;
    // ul** and ur** - if Bx is near zero, same as *-states
    UFluidVector<ndim, MyAtLeastDouble> Uleft_dst;
    UFluidVector<ndim, MyAtLeastDouble> Uright_dst;
    if (0.5 * Bx * Bx < 1e-30 * ptst)
    {
        Uleft_dst = Uleft_st;
        Uright_dst = Uright_st;
    }
    else
    {
        MyAtLeastDouble invsumd = 1.0 / (sqrtdl + sqrtdr);
        MyAtLeastDouble Bx_sign = (Bx > 0.0 ? 1.0 : -1.0);

        Uleft_dst.GetDensity() = Uleft_st.GetDensity();
        Uright_dst.GetDensity() = Uright_st.GetDensity();

        Uleft_dst.GetMomentumDensity()[0] = Uleft_st.GetMomentumDensity()[0];
        Uright_dst.GetMomentumDensity()[0] = Uright_st.GetMomentumDensity()[0];

        // eqn (59) of M&K
        MyAtLeastDouble tmp = invsumd * (sqrtdl * (Uleft_st.GetMomentumDensity()[1] * ulst_d_inv) +
                                         sqrtdr * (Uright_st.GetMomentumDensity()[1] * urst_d_inv) +
                                         Bx_sign * (Uright_st.GetBfld()[1] - Uleft_st.GetBfld()[1]));
        Uleft_dst.GetMomentumDensity()[1] = Uleft_dst.GetDensity() * tmp;
        Uright_dst.GetMomentumDensity()[1] = Uright_dst.GetDensity() * tmp;

        // eqn (60) of M&K
        tmp = invsumd * (sqrtdl * (Uleft_st.GetMomentumDensity()[2] * ulst_d_inv) +
                         sqrtdr * (Uright_st.GetMomentumDensity()[2] * urst_d_inv) +
                         Bx_sign * (Uright_st.GetBfld()[2] - Uleft_st.GetBfld()[2]));
        Uleft_dst.GetMomentumDensity()[2] = Uleft_dst.GetDensity() * tmp;
        Uright_dst.GetMomentumDensity()[2] = Uright_dst.GetDensity() * tmp;

        Uleft_dst.GetBfld()[0] = Uright_dst.GetBfld()[0] = Bx;

        // eqn (61) of M&K
        tmp =
            invsumd *
            (sqrtdl * Uright_st.GetBfld()[1] + sqrtdr * Uleft_st.GetBfld()[1] +
             Bx_sign * sqrtdl * sqrtdr *
                 ((Uright_st.GetMomentumDensity()[1] * urst_d_inv) - (Uleft_st.GetMomentumDensity()[1] * ulst_d_inv)));
        Uleft_dst.GetBfld()[1] = Uright_dst.GetBfld()[1] = tmp;

        // eqn (62) of M&K
        tmp =
            invsumd *
            (sqrtdl * Uright_st.GetBfld()[2] + sqrtdr * Uleft_st.GetBfld()[2] +
             Bx_sign * sqrtdl * sqrtdr *
                 ((Uright_st.GetMomentumDensity()[2] * urst_d_inv) - (Uleft_st.GetMomentumDensity()[2] * ulst_d_inv)));
        Uleft_dst.GetBfld()[2] = Uright_dst.GetBfld()[2] = tmp;

        // eqn (63) of M&K
        tmp = Sstar * Bx + (Uleft_dst.GetMomentumDensity()[1] * Uleft_dst.GetBfld()[1] +
                            Uleft_dst.GetMomentumDensity()[2] * Uleft_dst.GetBfld()[2]) /
                               Uleft_dst.GetDensity();
        Uleft_dst.GetEnergyDensity() = Uleft_st.GetEnergyDensity() - sqrtdl * Bx_sign * (vbstl - tmp);
        Uright_dst.GetEnergyDensity() = Uright_st.GetEnergyDensity() + sqrtdr * Bx_sign * (vbstr - tmp);
    }

    // Compute flux

    for (int k = 0; k < nvar; k++)
    {
        MyAtLeastDouble Uleft_dst_tmp = Uleft_dst[k];
        MyAtLeastDouble Uleft_st_tmp = Uleft_st[k];

        Uleft_dst[k] = Sleft_slow * (Uleft_dst[k] - Uleft_st[k]);
        Uleft_st[k] = Sleft_fast * (Uleft_st[k] - Uleft[k]);

        Uleft_dst[k] = Uleft_dst[k] + Uleft_st[k] - Sstar * Uleft_dst_tmp;
        Uleft_st[k] = Uleft_st[k] - Sstar * Uleft_st_tmp;

        MyAtLeastDouble Uright_dst_tmp = Uright_dst[k];
        MyAtLeastDouble Uright_st_tmp = Uright_st[k];

        Uright_dst[k] = Sright_slow * (Uright_dst[k] - Uright_st[k]) - Sstar * Uright_dst[k];
        Uright_st[k] = Sright_fast * (Uright_st[k] - Uright[k]) - Sstar * Uright_st[k];

        Uright_dst[k] = Uright_dst[k] + Uright_st[k] - Sstar * Uright_dst_tmp;
        Uright_st[k] = Uright_st[k] - Sstar * Uright_st_tmp;
    }

    if (Sleft_fast >= Sstar)
    {
        // return Fl if flow is supersonic
        flux = this->ComputeFlux1dAtFace(Wleft, Sstar);
    }
    else if (Sright_fast <= Sstar)
    {
        // return Fr if flow is supersonic
        flux = this->ComputeFlux1dAtFace(Wright, Sstar);
    }
    else if (Sleft_slow >= Sstar)
    {
        // return Fl*
        flux = this->ComputeFlux1d(Wleft) + Uleft_st;
    }
    else if (Sstar >= Sstar)
    {
        // return Fl**
        flux = this->ComputeFlux1d(Wleft) + Uleft_dst;
    }
    else if (Sright_slow > Sstar)
    {
        // return Fr**
        flux = this->ComputeFlux1d(Wright) + Uright_dst;
    }
    else
    {
        // return Fr*
        flux = this->ComputeFlux1d(Wright) + Uright_st;
    }

    if (zeroMassFlux)
    {
        flux.GetConservedBfld()[0] = -Sstar * Bx;
    }
    else
    {
        flux.GetConservedBfld()[0] = 0.0;
    }
#ifdef DIVBCLEANING_DEDNER
    // store information of phi_db in flux[iphi] (compare Hopkins&Raives eqation (E6))
    flux[iphi] = phi_bar_db;
#endif // DIVBCLEANING_DEDNE

    return true;
}

template class HlldRiemannSolver<mfm_numdims>;

} // namespace OpenGadget3

//-------------------------------------------------------------------------------------------------
