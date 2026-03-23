/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares member functions of the FluxSolver class.
 *
 * This file declares member functions of the FluxSolver class to compute
 * Godunov fluxes using a Riemann solver.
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
#include "FluxSolver.hpp"
#include "../CodeBase/allvars.hpp"
#include "Matrix.hpp"
#include "Vector.hpp"
#include <map>
#include <string>

//-------------------------------------------------------------------------------------------------
namespace OpenGadget3
{

/**
 * @brief Constructor for FluxSolver class.
 *
 * Initialize Riemann solvers based on eos.
 */
template <int ndim> FluxSolver<ndim>::FluxSolver(Eos<ndim> *const _eos) : eos(_eos)
{
    exactRiemann = new ExactRiemannSolver<ndim>(_eos, 8, (MyFloat)1.0e-4);
    roeRiemann = new RoeRiemannSolver<ndim>(_eos);
    hlleRiemann = new HlleRiemannSolver<ndim>(_eos);
    hllcRiemann = new HllcRiemannSolver<ndim, HLLC_RIEMANN_VERSION>(_eos);
    hllRiemann = new HllRiemannSolver<ndim>(_eos);
#ifdef MAGNETIC
    hlldRiemann = new HlldRiemannSolver<ndim>(_eos);
#endif // MAGNETIC
#ifdef GT_DUST
    dustRiemann = new DustRiemannSolver<ndim>(_eos);
#endif // GT_DUST
}

/**
 * @brief Destructor for FluxSolver class.
 */
template <int ndim> FluxSolver<ndim>::~FluxSolver()
{
#ifdef GT_DUST
    delete dustRiemann;
#endif // GT_DUST
#ifdef MAGNETIC
    delete hlldRiemann;
#endif // MAGNETIC
    delete hllRiemann;
    delete hllcRiemann;
    delete hlleRiemann;
    delete roeRiemann;
    delete exactRiemann;
}

/**
 * @brief Compute the numerical Godunov fluxes for a given Riemann problem with left and right states.
 */
template <int ndim>
FluxVector<ndim> FluxSolver<ndim>::ComputeFluxes(
    const bool zeroMassFlux, /**< [in] Compute fluxes in zero-mass flux frame */
    const Vector<ndim, MyAtLeastDouble> &rUnit, /**< [in] Unit vector on face */
    Vector<ndim, MyAtLeastDouble> &vFace, /**< [inout] Face velocity vector */
    WFluidVector<ndim, MyAtLeastDouble> &Wleft, /**< [inout] LHS primitive state */
    WFluidVector<ndim, MyAtLeastDouble> &Wright) /**< [inout] RHS primitive state */
{
    FluxVector<ndim, MyAtLeastDouble> flux;

    // Compute rotation and inverse rotation matrices
    const RotationMatrix<ndim, MyAtLeastDouble> rotMatrix =
        RotationMatrix<ndim, MyAtLeastDouble>::GetRotationMatrixFromVector(rUnit);
    const RotationMatrix<ndim, MyAtLeastDouble> invRotMatrix = rotMatrix.GetInverseMatrix();

    // Boost velocities to frame of moving frame
    for (int k = 0; k < ndim; k++)
        Wleft[k] -= vFace[k];
    for (int k = 0; k < ndim; k++)
        Wright[k] -= vFace[k];

    // Rotate velocity component so Riemann problem is now a 1d problem set along the x-axis
    Wleft = invRotMatrix * Wleft;
    Wright = invRotMatrix * Wright;

    assert(std::isnormal(Wleft[0]));
    assert(std::isnormal(Wright[0]));

#ifdef GT_DUST
    if (Wleft[NUMDIMS + 1] * Wright[NUMDIMS + 1] < 1e-30)
    {
        dustRiemann->ComputeFluxes(zeroMassFlux, rUnit, Wleft, Wright, vFace, flux);
    }
    else
#endif // GT_DUST
    {
#ifdef MAGNETIC
        hlldRiemann->ComputeFluxes(zeroMassFlux, rUnit, Wleft, Wright, vFace, flux);
#elif defined(RIEMANN_SOLVER_HLL)
        // First attempt to use the HLL solver; if an error is generated, then use the exact solver
        if (!hllRiemann->ComputeFluxes(zeroMassFlux, rUnit, Wleft, Wright, vFace, flux))
        {
            assert(std::isnormal(Wleft[0]));
            assert(std::isnormal(Wright[0]));
            exactRiemann->ComputeFluxes(zeroMassFlux, rUnit, Wleft, Wright, vFace, flux);
        }
#elif defined(RIEMANN_SOLVER_HLLC)
        if (!hllcRiemann->ComputeFluxes(zeroMassFlux, rUnit, Wleft, Wright, vFace, flux))
        {
            assert(std::isnormal(Wleft[0]));
            assert(std::isnormal(Wright[0]));
            exactRiemann->ComputeFluxes(zeroMassFlux, rUnit, Wleft, Wright, vFace, flux);
        }
#elif defined(RIEMANN_SOLVER_ROE)
        if (!roeRiemann->ComputeFluxes(zeroMassFlux, rUnit, Wleft, Wright, vFace, flux))
        {
            assert(std::isnormal(Wleft[0]));
            assert(std::isnormal(Wright[0]));
            exactRiemann->ComputeFluxes(zeroMassFlux, rUnit, Wleft, Wright, vFace, flux);
        }
#elif defined(RIEMANN_SOLVER_HLLE)
        if (!hlleRiemann->ComputeFluxes(zeroMassFlux, rUnit, Wleft, Wright, vFace, flux))
        {
            assert(std::isnormal(Wleft[0]));
            assert(std::isnormal(Wright[0]));
            exactRiemann->ComputeFluxes(zeroMassFlux, rUnit, Wleft, Wright, vFace, flux);
        }
#else // not any specif RIEMANN_SOLVER defined
        assert(std::isnormal(Wright[0]));
        exactRiemann->ComputeFluxes(zeroMassFlux, rUnit, Wleft, Wright, vFace, flux);
#endif // RIEMANN_SOLVER_...
    }

    // Rotate velocity (and magnetic field) component of flux back to orientation of original frame
    flux = rotMatrix * flux;

    if (zeroMassFlux)
    {
        flux.GetMass() = 0; // explicetely set to zero for MFM
    }

    // Add corrections to flux for boosting back to original lab frame
    // compare Pakmor+2011
    Vector<ndim, MyAtLeastDouble> fv;
    for (int k = 0; k < ndim; k++)
    {
        fv[k] = flux[k];
    }
    flux.GetEnergy() += Vector<ndim, MyAtLeastDouble>::DotProduct(vFace, fv);
    // for (int k=0; k<ndim; k++) flux[k] = flux.GetEnergy()*rUnit[k];
    if (!zeroMassFlux)
    {
        flux.GetEnergy() +=
            (MyAtLeastDouble)0.5 * vFace.GetMagnitudeSquared() * flux.GetMass(); // this term is zero for MFM
        for (int k = 0; k < ndim; k++)
        {
            flux[k] += vFace[k] * flux.GetMass(); // zero for MFM
        }
    }
#ifdef MAGNETIC
    MyAtLeastDouble Bx =
        0.5 *
        (Wleft[ibx] + Wright[ibx]); // Wleft/right are not rotated back, so this is the component normal to the face
    for (int k = 0; k < ndim; k++)
    {
        flux[ibx + k] -= vFace[k] * Bx; // Bx is the magnetic field component normal to the face
    }
#endif // MAGNETIC
    return flux;
}

template class FluxSolver<mfm_numdims>;

} // namespace OpenGadget3

//-------------------------------------------------------------------------------------------------
