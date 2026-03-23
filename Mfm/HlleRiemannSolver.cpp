/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares member functions of the HlleRiemannSolver class.
 *
 * This file declares member functions for the derived HlleRiemannSolver class based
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
#include "RiemannSolver.hpp"
#include <iostream>
#include <memory>
// #include "../CodeBase/allvars.hpp"

//-------------------------------------------------------------------------------------------------
namespace OpenGadget3
{

/**
 * @brief Compute the numerical fluxes based on the HLLE approximate Riemann solver.
 */
template <int ndim>
bool HlleRiemannSolver<ndim>::ComputeFluxes(
    const bool zeroMassFlux, /**< [in] Compute fluxes in zero-mass flux frame */
    const Vector<ndim, MyAtLeastDouble> &rUnit, /**< [in] Unit vector on face */
    WFluidVector<ndim, MyAtLeastDouble> &Wleft, /**< [in] LHS primitive state */
    WFluidVector<ndim, MyAtLeastDouble> &Wright, /**< [in] RHS primitive state */
    Vector<ndim, MyAtLeastDouble> &vFace, /**< [in] Face velocity vector */
    FluxVector<ndim, MyAtLeastDouble> &flux) const /**< [out] Flux vector */
{
    Vector<nvar, MyAtLeastDouble> valtilde; // Roe averaged values: soundspeed, velocity, entalpy
    Vector<nvar, MyAtLeastDouble> lambda; // eigenvalues

    static std::unique_ptr<RoeRiemannSolver<ndim>> roeSolver = std::make_unique<RoeRiemannSolver<ndim>>(eos);

    // Compute Roe averaged values
    roeSolver->ComputeAveragedValues(Wleft, Wright, valtilde);
    if (valtilde[irho] < 0.0)
    {
        valtilde[irho] = (MyAtLeastDouble)0.0;
    }

    // roeSolver->ComputeEigenvalues(valtilde, lambda); // segfault occurs in here (but only if we do not have output
    // before) As it is uncecesary, we can ignore it

    MyAtLeastDouble bp, bm;
    // bp = 1;
    // bm = -1;
    // compute hlle wave speeds
    // #ifdef HLLE_DIFFUSIVE
    //     MyAtLeastDouble bp = std::max(abs(valtilde[ivx]) + valtilde[irho],
    //                        std::max(abs(Wleft[ivx]) - eos->SoundSpeed(Wleft.GetSpecificInternalEnergy(gamma)),
    //                                 abs(Wright[ivx]) + eos->SoundSpeed(Wright.GetSpecificInternalEnergy(gamma))));
    //     MyAtLeastDouble bm = -bp;
    // #else // HLLE_DIFFUSIVE
    //     MyAtLeastDouble bp = std::max(lambda[ipress], Wright[ivx] +
    //     eos->SoundSpeed(Wright.GetSpecificInternalEnergy(gamma))); MyAtLeastDouble bm = std::min(lambda[irho],
    //     Wleft[ivx] - eos->SoundSpeed(Wleft.GetSpecificInternalEnergy(gamma)));
    // #endif // HLLE_DIFFUSIVE
    ComputeWaveSpeedEstimates(Wleft, Wright, valtilde, bm, bp);

    if (bm >= bp)
    {
        return false;
    }

    // If selecting zero-mass flux fame (e.g. for MFM), then move to frame of contact discontinuity
    if (zeroMassFlux)
    {
        const MyAtLeastDouble Sstar = 0.5 * (bp + bm); // get this from Einfeldt+1991  // Toro Eqn 11.139 / 11.136
        Wleft[ivx] -= Sstar;
        Wright[ivx] -= Sstar;
        vFace += Sstar * rUnit;
    }

    // Wleft[ivx] -= bm;
    // Wright[ivx] -= bp;

    // Compute flux depending on the different wave speeds in the simplified HLLE shock structure
    if (bm >= (MyAtLeastDouble)0.0)
    {
        flux = this->ComputeFlux1d(Wleft);
        // } else if ((bm < (MyAtLeastDouble)0.0)&&((MyAtLeastDouble)0.0 < bp)) {
        //   flux = ComputeHlleFlux1d(Wleft, Wright, bp, bm);
    }
    else if (bp <= (MyAtLeastDouble)0.0)
    {
        flux = this->ComputeFlux1d(Wright);
    }
    else
    {
        flux = ComputeHlleFlux1d(Wleft, Wright, bp, bm);
    }

    // Guarantee mass flux is zero (should be zero but in case of floating point rounding error)
    if (zeroMassFlux)
    {
        flux.GetMass() = (MyAtLeastDouble)0.0;
    }

    return true;
}

/**
 * @brief Compute central (Hlle) flux.
 *
 * Hlle Riemann solver, based on approach outlined by Einfeldt (1991).
 * Variable names often follow Einfeldt or Toro naming conventions so read paper/chapter for further details.
 */
template <int ndim>
FluxVector<ndim, MyAtLeastDouble> HlleRiemannSolver<ndim>::ComputeHlleFlux1d(
    const WFluidVector<ndim, MyAtLeastDouble> &Wleft, /**< [in] LHS fluid state vector */
    const WFluidVector<ndim, MyAtLeastDouble> &Wright, /**< [in] RHS fluid state vector */
    const MyAtLeastDouble bp, /**< [in] right signal velocity */
    const MyAtLeastDouble bm) const /**< [in] left signal velocity */
{
    const FluxVector<ndim, MyAtLeastDouble> fluxLeft = this->ComputeFlux1d(Wleft);
    const FluxVector<ndim, MyAtLeastDouble> fluxRight = this->ComputeFlux1d(Wright);
    // const UFluidVector<ndim, MyAtLeastDouble> Uleft(Wleft, gamma);
    // const UFluidVector<ndim, MyAtLeastDouble> Uright(Wright, gamma);
    FluxVector<ndim, MyAtLeastDouble> flux;

#ifdef HLLE_DIFFUSIVE
    for (int k = 0; k < nvar; k++)
    {
        flux[k] = (MyAtLeastDouble)0.5 * (fluxLeft[k] + fluxRight[k]) - bp * (Wright[k] - Wleft[k]);
    }
#else // HLLE_DIFFUSIVE
    const MyAtLeastDouble invbdiff = (MyAtLeastDouble)1.0 / (bp - bm);
    for (int k = 0; k < nvar; k++)
    {
        flux[k] = (bp * fluxLeft[k] - bm * fluxRight[k]) + bp * bm * (Wright[k] - Wleft[k]);
        flux[k] *= invbdiff;
    }
#endif // HLLE_DIFFUSIVE
    return flux;
}

/**
 * @brief Compute left and right wave speed estimates.
 *
 * Hlle Riemann solver, based on approach outlined by Einfeldt (1991).
 * Variable names often follow Einfeldt or Toro naming conventions so read paper/chapter for further details.
 */
template <int ndim>
void HlleRiemannSolver<ndim>::ComputeWaveSpeedEstimates(
    const WFluidVector<ndim, MyAtLeastDouble> &Wleft, /**< [in] LHS fluid state vector */
    const WFluidVector<ndim, MyAtLeastDouble> &Wright, /**< [in] RHS fluid state vector */
    const Vector<nvar, MyAtLeastDouble> &val, /**< [in] average values */
    MyAtLeastDouble &Sleft, /**< [out] Left travelling signal speed */
    MyAtLeastDouble &Sright) const /**< [out] Right travelling signal speed */
{
    // MyAtLeastDouble sqrtrhol = sqrt(Wleft.GetDensity());
    // MyAtLeastDouble sqrtrhor = sqrt(Wright.GetDensity());
    // MyAtLeastDouble invsqrtrhosum = 1.0 / (sqrtrhol + sqrtrhor);
    // MyAtLeastDouble dbar;
    // dbar = (sqrtrhol * pow(eos->SoundSpeed(Wleft.GetSpecificInternalEnergy(gamma)),2)
    //      + sqrtrhor * pow(eos->SoundSpeed(Wright.GetSpecificInternalEnergy(gamma)),2)) * invsqrtrhosum;
    // dbar += (MyAtLeastDouble)0.5 * sqrtrhol*sqrtrhor * pow(invsqrtrhosum,2);
    // dbar = sqrt(dbar);
    // Sleft = val[ivx] - dbar;
    // Sright = val[ivx] + dbar;
#ifdef HLLE_DIFFUSIVE
    Sright = std::max(abs(valtilde[ivx]) + valtilde[irho],
                      std::max(abs(Wleft[ivx]) - eos->SoundSpeed(Wleft.GetSpecificInternalEnergy(gamma), 1),
                               abs(Wright[ivx]) + eos->SoundSpeed(Wright.GetSpecificInternalEnergy(gamma))));
    Sleft = -Sright;
#else // HLLE_DIFFUSIVE
    Sright = std::max(val[ivx] + val[irho], Wright[ivx] + eos->SoundSpeed(Wright.GetSpecificInternalEnergy(gamma)));
    Sleft = std::min(val[ivx] - val[irho], Wleft[ivx] - eos->SoundSpeed(Wleft.GetSpecificInternalEnergy(gamma)));
#endif // HLLE_DIFFUSIVE
}

template class HlleRiemannSolver<mfm_numdims>;

} // namespace OpenGadget3

//-------------------------------------------------------------------------------------------------
