/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares the Vector class.
 *
 * This file declares a Vector class.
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
#ifndef _OPENGADGET3_VECTOR_HPP_
#define _OPENGADGET3_VECTOR_HPP_

#include <cmath>
#include <cstdlib>
#include <ostream>

#include "../CodeBase/precision.hpp"
#include "../System/assert.hpp"

//-------------------------------------------------------------------------------------------------
namespace OpenGadget3
{

/**
 * @brief   Basic 1d/2d/3d vector class for simplifying storage and calculations with vectors.
 * @author  D. A. Hubber, updated by F. Groth
 * @date    27/10/2017
 */
template <int ndim, typename T = MyFloat> class Vector
{
  private:
    T data[ndim]; /**< Basic array containing vector components */

  public:
    /**
     * @brief default constructor (initialize all entries to zero).
     */
    Vector()
    {
        for (int k = 0; k < ndim; k++)
        {
            data[k] = T(0.0);
        }
    }

    /**
     * @brief constructor (initialize all entries to given value).
     */
    Vector(const T value)
    {
        for (int k = 0; k < ndim; k++)
        {
            data[k] = value;
        }
    }

    /**
     * @brief constructor for 2d vector (initialize all entries to given values).
     */
    Vector(const T v0, const T v1)
    {
        assert(ndim == 2);
        data[0] = v0;
        data[1] = v1;
    }

    /**
     * @brief constructor for 3d vector (initialize all entries to given values).
     */
    Vector(const T v0, const T v1, const T v2)
    {
        assert(ndim == 3);
        data[0] = v0;
        data[1] = v1;
        data[2] = v2;
    }
    /**
     * @brief copy constructor.
     */
    template <typename U> Vector(const Vector<ndim, U> v)
    {
        for (int k = 0; k < ndim; k++)
        {
            data[k] = v[k];
        }
    }

    /**
     * @brief assignment operator (set all entries to given value).
     */
    inline void operator=(const T value)
    {
        assert(std::isfinite(value));
        for (int k = 0; k < ndim; k++)
        {
            data[k] = value;
        }
    }

    /**
     * @brief Return element at given index.
     */
    inline T &operator[](const int index)
    {
        assert(index >= 0 && index < ndim);
        return data[index];
    }

    /**
     * @brief Return element at given index.
     */
    inline const T &operator[](const int index) const
    {
        assert(index >= 0 && index < ndim);
        return data[index];
    }

    /**
     * @brief Vector (element-wise) addition operator.
     */
    template <typename U> inline Vector<ndim, T> operator+(const Vector<ndim, U> &otherVector) const
    {
        Vector<ndim, T> result;
        for (int k = 0; k < ndim; k++)
        {
            result[k] = this->data[k] + otherVector[k];
        }
        return result;
    }

    /**
     * @brief Vector (element-wise) substraction operator.
     */
    inline Vector<ndim, T> operator-(const Vector<ndim, T> &otherVector) const
    {
        Vector<ndim, T> result;
        for (int k = 0; k < ndim; k++)
        {
            result[k] = this->data[k] - otherVector[k];
        }
        return result;
    }

    /**
     * @brief Vector (element-wise) addition assignment operator.
     */
    inline Vector<ndim, T> operator+=(const Vector<ndim, T> &otherVector)
    {
        for (int k = 0; k < ndim; k++)
        {
            data[k] += otherVector[k];
        }
        return *this;
    }

    /**
     * @brief Vector (element-wise) substraction assignment operator.
     */
    template <typename U> inline void operator-=(const Vector<ndim, U> &otherVector)
    {
        for (int k = 0; k < ndim; k++)
        {
            data[k] -= otherVector[k];
        }
    }

    /**
     * @brief Vector scalar multiplication operator.
     */
    inline Vector<ndim, T> operator*(const T multFac)
    {
        assert(std::isfinite(multFac));
        Vector<ndim, T> result;
        for (int k = 0; k < ndim; k++)
        {
            result[k] = this->data[k] * multFac;
        }
        return result;
    }

    /**
     * @brief Vector scalar multiplication operator.
     */
    friend inline Vector<ndim, T> operator*(const T multFac, const Vector<ndim, T> &vec)
    {
        assert(std::isfinite(multFac));
        Vector<ndim, T> result;
        for (int k = 0; k < ndim; k++)
        {
            result[k] = vec[k] * multFac;
        }
        return result;
    }

    /**
     * @brief Vector scalar multiplication operator.
     */
    friend inline Vector<ndim, T> operator*(const Vector<ndim, T> &vec, const T multFac)
    {
        assert(std::isfinite(multFac));
        Vector<ndim, T> result;
        for (int k = 0; k < ndim; k++)
        {
            result[k] = vec[k] * multFac;
        }
        return result;
    }

    /**
     * @brief Vector scalar multiplication assignment operator.
     */
    void operator*=(const T multFac)
    {
        assert(std::isfinite(multFac));
        for (int k = 0; k < ndim; k++)
        {
            data[k] *= multFac;
        }
    }

    /**
     * @brief Vector scalar division assignment operator.
     */
    void operator/=(const T divFac)
    {
        assert(std::fabs(divFac) > T(0.0));
        const T invFac = T(1.0) / divFac;
        for (int k = 0; k < ndim; k++)
        {
            data[k] *= invFac;
        }
    }

    /**
     * @brief Vector output operator. Add all entries to output stream.
     */
    inline friend std::ostream &operator<<(std::ostream &out, const Vector<ndim, T> &vector)
    {
        for (int k = 0; k < ndim; k++)
        {
            out << vector[k] << " ";
        }
        // out << vector[ndim-1];
        return out;
    }

    /**
     * @brief Return vector magnitude (2-norm) squared.
     */
    inline T GetMagnitudeSquared() const
    {
        T magSqd = T(0.0);
        for (int k = 0; k < ndim; k++)
        {
            magSqd += data[k] * data[k];
        }
        return magSqd;
    }

    /**
     * @brief Return vector magnitude (2-norm).
     */
    inline T GetMagnitude() const
    {
        return sqrt(GetMagnitudeSquared());
    }

    /**
     * @brief Return unit vector in the same direction.
     */
    inline Vector<ndim, T> GetUnitVector() const
    {
        Vector<ndim, T> unitVector(*this);
        unitVector.Normalise();
        return unitVector;
    }

    /**
     * @brief Normalize the vector to become a unit vector.
     */
    inline void Normalise()
    {
        const T magSqd = GetMagnitudeSquared();
        if (magSqd > T(0.0))
        {
            const T invMag = T(1.0) / sqrt(magSqd);
            for (int k = 0; k < ndim; k++)
            {
                data[k] *= invMag;
            }
        }
    }

    /**
     * @brief Return scalar (dot) product of two 1d vectors.
     */
    inline static T DotProduct(const Vector<1> &v1, const Vector<1> &v2)
    {
        return v1[0] * v2[0];
    }

    /**
     * @brief Return scalar (dot) product of two 2d vectors.
     */
    inline static T DotProduct(const Vector<2> &v1, const Vector<2> &v2)
    {
        return v1[0] * v2[0] + v1[1] * v2[1];
    }

    /**
     * @brief Return scalar (dot) product of two 3d vectors.
     */
    inline static T DotProduct(const Vector<3> &v1, const Vector<3> &v2)
    {
        return v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2];
    }

    /**
     * @brief Return magnitude (2-norm) squared of difference between two 1d vectors.
     */
    inline static T DistanceSquared(const Vector<1> &v1, const Vector<1> &v2)
    {
        return (v2[0] - v1[0]) * (v2[0] - v1[0]);
    }

    /**
     * @brief Return magnitude (2-norm) squared of difference between two 2d vectors.
     */
    inline static T DistanceSquared(const Vector<2> &v1, const Vector<2> &v2)
    {
        return (v2[0] - v1[0]) * (v2[0] - v1[0]) + (v2[1] - v1[1]) * (v2[1] - v1[1]);
    }

    /**
     * @brief Return magnitude (2-norm) squared of difference between two 3d vectors.
     */
    inline static T DistanceSquared(const Vector<3> &v1, const Vector<3> &v2)
    {
        return (v2[0] - v1[0]) * (v2[0] - v1[0]) + (v2[1] - v1[1]) * (v2[1] - v1[1]) +
               (v2[2] - v1[2]) * (v2[2] - v1[2]);
    }

    /**
     * @brief Return magnitude (2-norm) of difference between two 1d vectors.
     */
    inline static T Distance(const Vector<ndim, T> &v1, const Vector<ndim, T> &v2)
    {
        return sqrt(DistanceSquared(v1, v2));
    }

    /**
     * @brief Return random vector (each component is a random value).
     */
    static inline Vector<ndim, T> GenerateRandomVector()
    {
        Vector<ndim, T> v;
        for (int k = 0; k < ndim; k++)
        {
            v[k] = T(rand() % RAND_MAX) / T(RAND_MAX);
        }
        return v;
    }

    /**
     * @brief Return random unit vector (normalized vector where each component is a random value).
     */
    static inline Vector<ndim, T> GenerateRandomUnitVector()
    {
        Vector<ndim, T> v;
        for (int k = 0; k < ndim; k++)
        {
            v[k] = T(2.0) * T(rand() % RAND_MAX) / T(RAND_MAX) - T(1.0);
        }
        v.Normalise();
        return v;
    }
#ifdef ACC
    T *get_raw()
    {
        return data;
    }
#endif
};

} // namespace OpenGadget3

//-------------------------------------------------------------------------------------------------
#endif // _OPENGADGET3_VECTOR_HPP_
