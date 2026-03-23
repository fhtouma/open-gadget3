/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares member functions of the DustRiemannSolver class.
 *
 * This file declares member functions for the derived DustRiemannSolver class based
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
 * @brief Compute the numerical fluxes for a dusty fluid
 */
template <int ndim>
bool DustRiemannSolver<ndim>::ComputeFluxes(const bool zeroMassFlux, /**< [in] Compute fluxes in zero-mass flux frame */
                                            const Vector<ndim> &rUnit, /**< [in] Unit vector on face */
                                            WFluidVector<ndim> &Wleft, /**< [in] LHS primitive state */
                                            WFluidVector<ndim> &Wright, /**< [in] RHS primitive state */
                                            Vector<ndim> &vFace, /**< [in] Face velocity vector */
                                            FluxVector<ndim> &flux) const /**< [out] Flux vector */
{

    if ((Wleft[ivx] > 0.) && (Wright[ivx] > 0.))
    {
        flux[irho] = Wleft[irho] * Wleft[ivx];
        flux[ivx] = Wleft[irho] * Wleft[ivx] * Wleft[ivx];
    }
    else if ((Wleft[ivx] < 0.) && (Wright[ivx] < 0.))
    {
        flux[irho] = Wright[irho] * Wright[ivx];
        flux[ivx] = Wright[irho] * Wright[ivx] * Wright[ivx];
    }
    else if ((Wleft[ivx] < 0.) && (Wright[ivx] > 0.))
    {
        flux[irho] = 0.;
        flux[ivx] = 0.;
    }
    else if ((Wleft[ivx] > 0.) && (Wright[ivx] < 0.))
    {
        flux[irho] = Wleft[irho] * Wleft[ivx] + Wright[irho] * Wright[ivx];
        flux[ivx] = Wleft[irho] * Wleft[ivx] * Wleft[ivx] + Wright[irho] * Wright[ivx] * Wright[ivx];
    }

    return true;
}

template class DustRiemannSolver<mfm_numdims>;

} // namespace OpenGadget3

//-------------------------------------------------------------------------------------------------
