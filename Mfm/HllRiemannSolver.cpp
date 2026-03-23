/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares member functions of the HllRiemannSolver class.
 *
 * This file declares member functions for the derived HllRiemannSolver class based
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
#include <memory>

//-------------------------------------------------------------------------------------------------
namespace OpenGadget3
{

/**
 * @brief Compute the numerical fluxes based on the HLL approximate Riemann solver.
 */
template <int ndim>
bool HllRiemannSolver<ndim>::ComputeFluxes(const bool zeroMassFlux, /**< [in] Compute fluxes in zero-mass flux frame */
                                           const Vector<ndim, MyAtLeastDouble> &rUnit, /**< [in] Unit vector on face */
                                           WFluidVector<ndim, MyAtLeastDouble> &Wleft, /**< [in] LHS primitive state */
                                           WFluidVector<ndim, MyAtLeastDouble> &Wright, /**< [in] RHS primitive state */
                                           Vector<ndim, MyAtLeastDouble> &vFace, /**< [in] Face velocity vector */
                                           FluxVector<ndim, MyAtLeastDouble> &flux) const /**< [out] Flux vector */
{
    MyAtLeastDouble Sleft; // Left-travelling wave speed of star region
    MyAtLeastDouble Sright; // Right-travelling wave speed of star region

    // Compute left and right wave speeds, and the speed of the star region
    ComputeWaveSpeedEstimates(Wleft, Wright, Sleft, Sright);

    // If wave speed estimates are invalid (e.g. Sleft and Sright are converging), then signify failure of
    // approximate HLL solver (by returning false) to allow the use of the ExactRiemannSolver instead
    if (Sleft >= Sright)
    {
        return false;
    }

    // If selecting zero-mass flux fame (e.g. for MFM), then move to frame of contact discontinuity
    if (zeroMassFlux)
    {
        std::unique_ptr<HllcRiemannSolver<ndim, HLLC_RIEMANN_VERSION>> hllcSolver =
            std::make_unique<HllcRiemannSolver<ndim, HLLC_RIEMANN_VERSION>>(eos);
        const MyAtLeastDouble Sstar = hllcSolver->ComputeStarVelocity(Wleft, Wright, Sleft, Sright);
        Wleft[ivx] -= Sstar;
        Wright[ivx] -= Sstar;
        vFace += Sstar * rUnit;
    }

    // Compute flux depending on the different wave speeds in the simplified HLL shock structure
    if (Sleft >= MyAtLeastDouble(0.0))
    {
        flux = this->ComputeFlux1d(Wleft);
    }
    else if (Sright <= MyAtLeastDouble(0.0))
    {
        flux = this->ComputeFlux1d(Wright);
    }
    else
    {
        flux = ComputeHllFlux1d(Wleft, Wright, Sleft, Sright);
    }

    // Guarantee mass flux is zero (should be zero but in case of floating point rounding error)
    if (zeroMassFlux)
    {
        flux.GetMass() = MyAtLeastDouble(0.0);
    }

    return true;
}

/**
 * @brief Compute the left and right wave speed estimates for HLL Riemann solver.
 *
 * HLL Riemann solver, based on approach outlined by Toro (1999).
 * Variable names often follow Toro naming conventions so read chapter for further details.
 */
template <int ndim>
void HllRiemannSolver<ndim>::ComputeWaveSpeedEstimates(
    const WFluidVector<ndim, MyAtLeastDouble> &Wleft, /**< [in] LHS fluid state vector */
    const WFluidVector<ndim, MyAtLeastDouble> &Wright, /**< [in] RHS fluid state vector */
    MyAtLeastDouble &Sleft, /**< [out] Left travelling signal speed */
    MyAtLeastDouble &Sright) const /**< [out] Right travelling signal speed */
{
    Sleft = Wleft[ivx] - eos->SoundSpeed(Wleft.GetSpecificInternalEnergy(gamma));
    Sright = Wright[ivx] + eos->SoundSpeed(Wright.GetSpecificInternalEnergy(gamma));
    /*Sleft = std::min(Wleft[ivx] - eos->SoundSpeed(Wleft.GetSpecificInternalEnergy(gamma)),
       Wright[ivx] - eos->SoundSpeed(Wright.GetSpecificInternalEnergy(gamma)));
       Sright = std::max((Wleft[ivx] + eos->SoundSpeed(Wleft.GetSpecificInternalEnergy(gamma)),
       Wright[ivx] + eos->SoundSpeed(Wright.GetSpecificInternalEnergy(gamma)));); */
}

/**
 * @brief Compute the central (HLL) state vector for HLL Riemann solver.
 *
 * HLL Riemann solver, based on approach outlined by Toro (1999).
 * Variable names often follow Toro naming conventions so read chapter for further details.
 */
template <int ndim>
UFluidVector<ndim, MyAtLeastDouble> HllRiemannSolver<ndim>::ComputeHllStateVector(
    const WFluidVector<ndim, MyAtLeastDouble> &Wleft, ///< [in] LHS fluid state vector
    const WFluidVector<ndim, MyAtLeastDouble> &Wright, ///< [in] RHS fluid state vector
    const MyAtLeastDouble Sleft, ///< [out] Left travelling signal speed
    const MyAtLeastDouble Sright) const ///< [out] Right travelling signal speed
{
    const FluxVector<ndim, MyAtLeastDouble> fluxLeft = this->ComputeFlux1d(Wleft);
    const FluxVector<ndim, MyAtLeastDouble> fluxRight = this->ComputeFlux1d(Wright);
    const UFluidVector<ndim, MyAtLeastDouble> Uleft(Wleft, gamma);
    const UFluidVector<ndim, MyAtLeastDouble> Uright(Wright, gamma);
    const MyAtLeastDouble invSdiff = MyAtLeastDouble(1.0) / (Sright - Sleft);
    UFluidVector<ndim, MyAtLeastDouble> Ustar;
    for (int k = 0; k < nvar; k++)
    {
        Ustar[k] = Uright[k] * Sright - Uleft[k] * Sleft + fluxLeft[k] - fluxRight[k];
        Ustar[k] *= invSdiff;
    }
    return Ustar;
}

/**
 * @brief Compute the central (HLL) flux for HLL Riemann solver.
 *
 * HLL Riemann solver, based on approach outlined by Toro (1999).
 * Variable names often follow Toro naming conventions so read chapter for further details.
 */
template <int ndim>
FluxVector<ndim, MyAtLeastDouble> HllRiemannSolver<ndim>::ComputeHllFlux1d(
    const WFluidVector<ndim, MyAtLeastDouble> &Wleft, ///< [in] LHS fluid state vector
    const WFluidVector<ndim, MyAtLeastDouble> &Wright, ///< [in] RHS fluid state vector
    const MyAtLeastDouble Sleft, ///< [out] Left travelling signal speed
    const MyAtLeastDouble Sright) const ///< [out] Right travelling signal speed
{
    const FluxVector<ndim, MyAtLeastDouble> fluxLeft = this->ComputeFlux1d(Wleft);
    const FluxVector<ndim, MyAtLeastDouble> fluxRight = this->ComputeFlux1d(Wright);
    const UFluidVector<ndim, MyAtLeastDouble> Uleft(Wleft, gamma);
    const UFluidVector<ndim, MyAtLeastDouble> Uright(Wright, gamma);
    const MyAtLeastDouble invSdiff = MyAtLeastDouble(1.0) / (Sright - Sleft);
    FluxVector<ndim, MyAtLeastDouble> flux;
    for (int k = 0; k < nvar; k++)
    {
        flux[k] = Sright * fluxLeft[k] - Sleft * fluxRight[k] + Sleft * Sright * (Uright[k] - Uleft[k]);
        flux[k] *= invSdiff;
    }
    return flux;
}

template class HllRiemannSolver<mfm_numdims>;

} // namespace OpenGadget3

//-------------------------------------------------------------------------------------------------
