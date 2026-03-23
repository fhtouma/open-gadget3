/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares the FluxSolver class.
 *
 * This file declares the FluxSolver class to compute Godunov fluxes using a
 * Riemann solver.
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
#ifndef _OPENGADGET3_FLUX_SOLVER_HPP_
#define _OPENGADGET3_FLUX_SOLVER_HPP_

#include "../CodeBase/precision.hpp"
#include "FluidVector.hpp"
#include "RiemannSolver.hpp"
#include <cstdlib>
#include <string>

//-------------------------------------------------------------------------------------------------
namespace OpenGadget3
{

/**
 * @brief   Class to compute the Godunov flux using the chosen Riemann solver algorithm.
 * @author  S. Heigl & D. A. Hubber
 * @date    13/02/2018
 */
template <int ndim> class FluxSolver
{
  private:
    Eos<ndim> *const eos;
    ExactRiemannSolver<ndim> *exactRiemann;
    RoeRiemannSolver<ndim> *roeRiemann;
    HlleRiemannSolver<ndim> *hlleRiemann;
    HllcRiemannSolver<ndim, HLLC_RIEMANN_VERSION> *hllcRiemann;
    HllRiemannSolver<ndim> *hllRiemann;
#ifdef MAGNETIC
    HlldRiemannSolver<ndim> *hlldRiemann;
#endif // MAGNETIC
#ifdef GT_DUST
    DustRiemannSolver<ndim> *dustRiemann;
#endif // GT_DUST

  public:
    static const int ivx = 0;
    static const int ivy = 1;
    static const int ivz = 2;
    static const int irho = ndim;
    static const int ipress = ndim + 1;
#ifdef MAGNETIC
    static const int ibx = ndim + 2;
    static const int iby = ibx + 1;
    static const int ibz = iby + 1;
#ifdef DIVBCLEANING_DEDNER
    static const int iphi = ibz + 1;
#endif // DIVBCLEANING_DEDNER
#endif // MAGNETIC

    /**
     * @brief Constructor for FluxSolver class.
     *
     * Initialize Riemann solvers based on eos.
     */
    FluxSolver(Eos<ndim> *const);
    /**
     * @brief Destructor for FluxSolver class.
     */
    ~FluxSolver();
    // follow the rule of three: as we user define a destructor, we should also define the copy constructor and copy
    // assignment operator:
    /**
     * @brief Copy constructor for FluxSolver class.
     */
    FluxSolver(FluxSolver<ndim> const &other)
        : eos{other.eos}, exactRiemann{other.exactRiemann}, roeRiemann{other.roeRiemann},
          hlleRiemann{other.hlleRiemann}, hllcRiemann{other.hllcRiemann}, hllRiemann{other.hllRiemann}
#ifdef MAGNETIC
          ,
          hlldRiemann{other.hlldRiemann}
#endif // MAGNETIC
#ifdef GT_DUST
          ,
          dustRiemann{other.dustRiemann}
#endif // GT_DUST
    {
    }
    /**
     * @brief Copy assignment operator for FluxSolver class (deleted).
     */
    FluxSolver<ndim> operator=(const FluxSolver<ndim> &other) =
        delete; // as eos is const, we delete the copy assignment operator

    /**
     * @brief Compute the numerical Godunov fluxes for a given Riemann problem with left and right states.
     */
    FluxVector<ndim> ComputeFluxes(const bool, const Vector<ndim, MyAtLeastDouble> &, Vector<ndim, MyAtLeastDouble> &,
                                   WFluidVector<ndim, MyAtLeastDouble> &, WFluidVector<ndim, MyAtLeastDouble> &);
};
} // namespace OpenGadget3
//-------------------------------------------------------------------------------------------------
#endif // _OPENGADGET3_FLUX_SOLVER_HPP_
