/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares member functions of the ExactRiemannSolver class.
 *
 * This file declares member functions for the derived ExactRiemannSolver class based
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

//-------------------------------------------------------------------------------------------------
namespace OpenGadget3
{

/**
 * @brief Compute fluxes for Exact Riemann solver, based on approach outlined by Toro (1999).
 */
template <int ndim>
bool ExactRiemannSolver<ndim>::ComputeFluxes(
    const bool zeroMassFlux, /**< [in] Compute fluxes in zero-mass flux frame */
    const Vector<ndim, MyAtLeastDouble> &rUnit, /**< [in] Unit vector on face */
    WFluidVector<ndim, MyAtLeastDouble> &Wleft, /**< [in] LHS primitive state */
    WFluidVector<ndim, MyAtLeastDouble> &Wright, /**< [in] RHS primitive state */
    Vector<ndim, MyAtLeastDouble> &vFace, /**< [inout] Face velocity vector */
    FluxVector<ndim, MyAtLeastDouble> &flux) const /**< [out] Flux vector */
{
    const MyAtLeastDouble cl = eos->SoundSpeed(Wleft.GetSpecificInternalEnergy(gamma));
    const MyAtLeastDouble cr = eos->SoundSpeed(Wright.GetSpecificInternalEnergy(gamma));
    MyAtLeastDouble uStar; // Velocity in star region
    MyAtLeastDouble pStar; // Pressure in star region
    MyAtLeastDouble u; // Riemann solver state velocity
    MyAtLeastDouble d; // Riemann solver state density
    MyAtLeastDouble p; // Riemann solver state pressure
    WFluidVector<ndim, MyAtLeastDouble> Wface; // Riemann solver state vector

    // Compute p and u values at interface (in star region)
    ComputeStarRegion(Wleft.GetDensity(), Wright.GetDensity(), Wleft.GetVelocity()[0], Wright.GetVelocity()[0],
                      Wleft.GetPressure(), Wright.GetPressure(), cl, cr, uStar, pStar);

    // If not a vacuum state (i.e. pStar > 0), then sample solution
    //---------------------------------------------------------------------------------------------
    if (pStar > small_float)
    {
        SampleExactSolution(MyAtLeastDouble(0.0), pStar, uStar, Wleft.GetPressure(), Wright.GetPressure(),
                            Wleft.GetDensity(), Wright.GetDensity(), cl, cr, Wleft.GetVelocity()[0],
                            Wright.GetVelocity()[0], p, d, u);

        // Copy Riemann solver state
        Wface.GetVelocity()[0] = u;
        Wface.GetDensity() = d;
        Wface.GetPressure() = p;

        // If selecting face that moves with the star region velocity (i.e. so mass flux is zero),
        // then re-set face velocity to match star region (in x-direction)
#ifndef GT_DUST
        if (zeroMassFlux)
        {
            Wface.GetVelocity()[0] = MyAtLeastDouble(0.0);
            for (int k = 0; k < ndim; k++)
            {
                vFace[k] += u * rUnit[k];
            }
        }
        // Otherwise, calculate transverse velocity fluxes from upwind direction
        else
        {
            if (u > MyAtLeastDouble(0.0))
            {
                Wface = Wleft;
            }
            else
            {
                Wface = Wright;
            }
        }
#endif // GT_DUST

        flux = this->ComputeFlux1d(Wface);
        Wface.GetVelocity()[0] += vFace[0];

        return true;
    }
    // Otherwise assume vacuum state conditions
    //---------------------------------------------------------------------------------------------
    else
    {
        flux = MyAtLeastDouble(0.0);
        return false;
    }
    //---------------------------------------------------------------------------------------------
}

/**
 * @brief Compute the star region for Exact Riemann solver, based on approach outlined by Toro (1999).
 *
 * Variable names often follow Toro naming conventions so read chapter for further details.
 */
template <int ndim>
void ExactRiemannSolver<ndim>::ComputeStarRegion(const MyAtLeastDouble dl, /**< [in] LHS density */
                                                 const MyAtLeastDouble dr, /**< [in] RHS density */
                                                 const MyAtLeastDouble ul, /**< [in] LHS velocity */
                                                 const MyAtLeastDouble ur, /**< [in] RHS velocity */
                                                 const MyAtLeastDouble pl, /**< [in] LHS pressure */
                                                 const MyAtLeastDouble pr, /**< [in] RHS pressure */
                                                 const MyAtLeastDouble cl, /**< [in] LHS sound speed */
                                                 const MyAtLeastDouble cr, /**< [in] RHS sound speed */
                                                 MyAtLeastDouble &uStar, /**< [out] Velocity of intermediate state */
                                                 MyAtLeastDouble &pStar) const /**< [out] Intermediate pressure state */
{
    const MyAtLeastDouble Al = g5 / dl; // ..
    const MyAtLeastDouble Ar = g5 / dr; // ..
    const MyAtLeastDouble Bl = pl * g6; // ..
    const MyAtLeastDouble Br = pr * g6; // ..
    const MyAtLeastDouble quser = (MyAtLeastDouble)2.0; // First guess of solution
    const MyAtLeastDouble cup = (MyAtLeastDouble)0.25 * (dl + dr) * (cl + cr); // ..
    const MyAtLeastDouble pmin = std::min(pl, pr); // ..
    const MyAtLeastDouble pmax = std::max(pl, pr); // ..
    int iteration = 0; // Iteration counter
    MyAtLeastDouble fl; // Left-state variable
    MyAtLeastDouble flprime; // Left-state variable gradient
    MyAtLeastDouble fr; // Right-state variable
    MyAtLeastDouble frprime; // Right-state variable gradient
    MyAtLeastDouble pold; // Old intermediate pressure
    MyAtLeastDouble ppv; // Primitive Variable pressure

    // Check all input variables are valid numbers
    assert(std::isnormal(dl));
    assert(std::isnormal(dr));
    assert(std::isnormal(pl));
    assert(std::isnormal(pr));
    assert(std::isnormal(cl));
    assert(std::isnormal(cr));

    // Check for vacuum condition
    if (cl + cr - g7 * (ur - ul) <= MyAtLeastDouble(0.0))
    {
        pStar = (MyAtLeastDouble)0.0;
        uStar = (MyAtLeastDouble)0.0;
        return;
    }

    // Compute guess for pStar from Primitive Variable Riemann Solver
    ppv = MyAtLeastDouble(0.5) * (pl + pr) + MyAtLeastDouble(0.5) * (ul - ur) * cup;
    ppv = std::max(MyAtLeastDouble(0.0), ppv);

    // Select PVRS Riemann Solver
    if (pmax / pmin <= quser && pmin <= ppv && ppv <= pmax)
    {
        pStar = ppv;
    }
    // Select two-rarefaction Riemann Solver
    else if (ppv < pmin)
    {
        const MyAtLeastDouble pq = pow(pl / pr, g1);
        const MyAtLeastDouble um =
            (pq * ul / cl + ur / cr + g4 * (pq - MyAtLeastDouble(1.0))) / (pq / cl + MyAtLeastDouble(1.0) / cr);
        const MyAtLeastDouble ptl = MyAtLeastDouble(1.0) + g7 * (ul - um) / cl;
        const MyAtLeastDouble ptr = MyAtLeastDouble(1.0) + g7 * (um - ur) / cr;
        pStar = MyAtLeastDouble(0.5) * (pl * pow(ptl, g3) + pr * pow(ptr, g3));
    }
    // Select two-shock Riemann Solver with PVRS as estimate
    else
    {
        const MyAtLeastDouble gel = sqrt((g5 / dl) / (g6 * pl + ppv));
        const MyAtLeastDouble ger = sqrt((g5 / dr) / (g6 * pr + ppv));
        pStar = (gel * pl + ger * pr - (ur - ul)) / (gel + ger);
    }

    pStar = std::max(pStar, MyAtLeastDouble(small_float));
    assert(std::isnormal(pStar));

    // Main iteration loop
    //---------------------------------------------------------------------------------------------
    do
    {
        iteration++;

        // Calculate contribution to f and fprime for LHS
        if (pStar > pl)
        {
            fl = (pStar - pl) * sqrt(Al / (pStar + Bl));
            flprime =
                sqrt(Al / (pStar + Bl)) * (MyAtLeastDouble(1.0) - MyAtLeastDouble(0.5) * (pStar - pl) / (pStar + Bl));
        }
        else
        {
            fl = g4 * cl * (pow(pStar / pl, g1) - MyAtLeastDouble(1.0));
            flprime = pow(pStar / pl, -g2) / (dl * cl);
        }

        // Calculate contribution to f and fprime for RHS
        if (pStar > pr)
        {
            fr = (pStar - pr) * sqrt(Ar / (pStar + Br));
            frprime =
                sqrt(Ar / (pStar + Br)) * (MyAtLeastDouble(1.0) - MyAtLeastDouble(0.5) * (pStar - pr) / (pStar + Br));
        }
        else
        {
            fr = g4 * cr * (pow(pStar / pr, g1) - MyAtLeastDouble(1.0));
            frprime = pow(pStar / pr, -g2) / (dr * cr);
        }

        // Perform Newton-Raphson iteration
        pold = pStar;
        pStar = pStar - (fl + fr + ur - ul) / (flprime + frprime);

        // Check if convergence has been achieved
        if (pStar < MyAtLeastDouble(1.0e-30))
        {
            pStar = MyAtLeastDouble(1.0e-30); // this could also be smaller than zero
        }
        else if ((MyAtLeastDouble)2.0 * fabs(pStar - pold) / (pStar + pold) < tolerance)
        {
            break;
        }

        assert(std::isnormal(pStar));

    } while (iteration < maxNumIterations);
    //---------------------------------------------------------------------------------------------

    // Compute velocity of star region
    uStar = MyAtLeastDouble(0.5) * (ul + ur) + MyAtLeastDouble(0.5) * (fr - fl);
    assert(std::isfinite(uStar));

    return;
}

/**
 * @brief Samples the solution of the Exact Riemann solver at the given LHS and RHS states.
 */
template <int ndim>
void ExactRiemannSolver<ndim>::SampleExactSolution(const MyAtLeastDouble s, ///< [in] (Dimensionless) position in shock
                                                   const MyAtLeastDouble pStar, ///< [in] Pressure of star region
                                                   const MyAtLeastDouble uStar, ///< [in] Velocity of star region
                                                   const MyAtLeastDouble pl, ///< [in] LHS pressure
                                                   const MyAtLeastDouble pr, ///< [in] RHS pressure
                                                   const MyAtLeastDouble dl, ///< [in] LHS density
                                                   const MyAtLeastDouble dr, ///< [in] RHS density
                                                   const MyAtLeastDouble cl, ///< [in] LHS sound speed
                                                   const MyAtLeastDouble cr, ///< [in] RHS sound speed
                                                   const MyAtLeastDouble ul, ///< [in] LHS velocity
                                                   const MyAtLeastDouble ur, ///< [in] RHS velocity
                                                   MyAtLeastDouble &p, ///< [out] Pressure at s
                                                   MyAtLeastDouble &d, ///< [out] Density at s
                                                   MyAtLeastDouble &u) const ///< [out] Velocity at s
{

    // If sampling point lies to the left of the contact discontinuity
    //---------------------------------------------------------------------------------------------
    if (s <= uStar)
    {

        // Left rarefaction
        //-------------------------------------------------------------------------------------------
        if (pStar <= pl)
        {
            const MyAtLeastDouble sh = ul - cl;

            // Sampled point is left data state
            if (s <= sh)
            {
                d = dl;
                u = ul;
                p = pl;
            }
            else
            {
                const MyAtLeastDouble cm = cl * pow(pStar / pl, g1);
                const MyAtLeastDouble st = uStar - cm;

                // Sample point is star left state
                if (s > st)
                {
                    d = dl * pow(pStar / pl, invgamma);
                    u = uStar;
                    p = pStar;
                }
                // Sampled point is inside left fan
                else
                {
                    const MyAtLeastDouble c = g5 * (cl + g7 * (ul - s));
                    u = g5 * (cl + g7 * ul + s);
                    d = dl * pow(c / cl, g4);
                    p = pl * pow(c / cl, g3);
                }
            }
        }

        // Left shock
        //-------------------------------------------------------------------------------------------
        else
        {
            const MyAtLeastDouble pml = pStar / pl;
            const MyAtLeastDouble sl = ul - cl * sqrt(g2 * pml + g1);

            // Sampled point is left data state
            if (s <= sl)
            {
                d = dl;
                u = ul;
                p = pl;
            }
            // Sampled point is star left state
            else
            {
                d = dl * (pml + g6) / (pml * g6 + MyAtLeastDouble(1.0));
                u = uStar;
                p = pStar;
            }
        }
        //-------------------------------------------------------------------------------------------
    }
    // Sampling point lies to the right of the contact discontinuity
    //---------------------------------------------------------------------------------------------
    else
    {

        // Right shock
        //-------------------------------------------------------------------------------------------
        if (pStar >= pr)
        {
            const MyAtLeastDouble pmr = pStar / pr;
            const MyAtLeastDouble sr = ur + cr * sqrt(g2 * pmr + g1);

            // Sampled point is right data state
            if (s >= sr)
            {
                d = dr;
                u = ur;
                p = pr;
            }
            // Sampled point is star right state
            else
            {
                d = dr * (pmr + g6) / (pmr * g6 + MyAtLeastDouble(1.0));
                u = uStar;
                p = pStar;
            }
        }
        // Right rarefaction
        //-------------------------------------------------------------------------------------------
        else
        {
            const MyAtLeastDouble sh = ur + cr;

            // Sampled point is left data state
            if (s >= sh)
            {
                d = dr;
                u = ur;
                p = pr;
            }
            else
            {
                const MyAtLeastDouble cm = cr * pow(pStar / pr, g1);
                const MyAtLeastDouble st = uStar + cm;

                // Sample point is star right state
                if (s <= st)
                {
                    d = dr * pow(pStar / pr, invgamma);
                    u = uStar;
                    p = pStar;
                }
                // Sampled point is inside left fan
                else
                {
                    const MyAtLeastDouble c = g5 * (cr - g7 * (ur - s));
                    u = g5 * (-cr + g7 * ur + s);
                    d = dr * pow(c / cr, g4);
                    p = pr * pow(c / cr, g3);
                }
            }
        }
    }
    //---------------------------------------------------------------------------------------------

    assert(std::isnormal(p));
    assert(std::isfinite(d));
    assert(std::isfinite(u));

    return;
}

template class ExactRiemannSolver<mfm_numdims>;

} // namespace OpenGadget3

//-------------------------------------------------------------------------------------------------
