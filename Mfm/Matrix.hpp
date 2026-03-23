/*
 * @file
 * This file is part of the developer version of GADGET3 and contains
 * the license conditions for its usage.
 *
 * @brief declares the Matrix classes.
 *
 * This file declares a parent Matrix class with derived classes e.g. for
 * SquareMatrix and RotationMatrix.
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
#ifndef _OPENGADGET3_MATRIX_HPP_
#define _OPENGADGET3_MATRIX_HPP_

#include "../CodeBase/precision.hpp"
#include "../CodeBase/verbose.hpp"
#include "../System/assert.hpp"
#include "Eos.hpp"
#include "FluidVector.hpp"
#include "Vector.hpp"
#include <cmath>
#include <cstdlib>
#include <limits>
#include <math.h>

//-------------------------------------------------------------------------------------------------
namespace OpenGadget3
{

/**
 * @brief   General matrix class for storing data in column-major order (similar to C/C++ arrays)
 * @author  S. Heigl & D. A. Hubber, updated by F. Groth
 * @date    13/02/2018
 */
template <int M, int N, typename T = MyFloat> class Matrix
{
  protected:
    T data[M][N]; /**< Matrix data */

  public:
    /**
     * @brief default constructor.
     *
     * Initialize all entries to zero.
     */
    Matrix()
    {
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < N; j++)
            {
                data[i][j] = T(0.0);
            }
        }
    }

    /**
     * @brief constructor.
     *
     * Initialize all entries with given value.
     */
    Matrix(const T value)
    {
        assert(std::isfinite(value));
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < N; j++)
            {
                data[i][j] = value;
            }
        }
    }

    /**
     * @brief copy constructor.
     */
    template <typename U> Matrix(const Matrix<M, N, U> other)
    {
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < N; j++)
            {
                data[i][j] = other(i, j);
            }
        }
    }

    /**
     * @brief static function to generate random matrix.
     */
    static inline Matrix<M, N, T> GenerateRandomMatrix()
    {
        Matrix<M, N, T> randMatrix;
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < N; j++)
            {
                randMatrix(i, j) = T(rand() % RAND_MAX) / T(RAND_MAX);
            }
        }
        return randMatrix;
    }

    /**
     * @brief operator to set all entries to given value.
     */
    Matrix<M, N, T> operator=(const T value)
    {
        assert(std::isfinite(value));
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < N; j++)
            {
                data[i][j] = value;
            }
        }
        return *this;
    }

    /**
     * @brief matrix multiplication operator.
     */
    template <int P> Matrix<M, P, T> operator*(const Matrix<N, P, T> &other) const
    {
        Matrix<M, P, T> product;
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < P; j++)
            {
                for (int k = 0; k < N; k++)
                {
                    product(i, j) += data[i][k] * other(k, j);
                }
            }
        }
        return product;
    }

    /**
     * @brief operator to access element at given indices.
     */
    T &operator()(const int rindex, const int cindex)
    {
        assert(rindex >= 0 && rindex < M);
        assert(cindex >= 0 && cindex < N);
        return data[rindex][cindex];
    }

    /**
     * @brief const operator to access element at given indices.
     */
    const T &operator()(const int rindex, const int cindex) const
    {
        assert(rindex >= 0 && rindex < M);
        assert(cindex >= 0 && cindex < N);
        return data[rindex][cindex];
    }

    /**
     * @brief matrix addition operator.
     */
    Matrix<M, N, T> operator+(const Matrix<M, N, T> &other)
    {
        Matrix<M, N, T> result;
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < N; j++)
            {
                result(i, j) = this->data[i][j] + other(i, j);
            }
        }
        return result;
    }

    /**
     * @brief matrix substraction operator.
     */
    Matrix<M, N, T> operator-(const Matrix<M, N, T> &other)
    {
        Matrix<M, N, T> result;
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < N; j++)
            {
                result(i, j) = this->data[i][j] - other(i, j);
            }
        }
        return result;
    }

    /**
     * @brief scalar multiplication operator for matrix.
     */
    Matrix<M, N, T> operator*(const T scalar)
    {
        Matrix<M, N, T> result;
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < N; j++)
            {
                result(i, j) = this->data[i][j] * scalar;
            }
        }
        return result;
    }

    /**
     * @brief output operator, add all entries to output stream.
     */
    friend std::ostream &operator<<(std::ostream &out, const Matrix<M, N, T> &matrix)
    {
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < N; j++)
            {
                out << matrix(i, j) << " ";
            }
        }
        return out;
    }

    /**
     * @brief Get the sum of all entries
     */
    inline T GetSum() const
    {
        T sum = T(0.0);
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < N; j++)
            {
                sum += data[i][j];
            }
        }
        return sum;
    }

    /**
     * @brief Return transpose of Matrix.
     */
    inline Matrix<N, M, T> GetTranspose() const
    {
        Matrix<N, M, T> transpose;
        for (int i = 0; i < M; i++)
        {
            for (int j = 0; j < N; j++)
            {
                transpose(j, i) = data[i][j];
            }
        }
        return transpose;
    }

    /**
     * @brief Return general determinant (not defined for general matrix class).
     */
    T GetDeterminant() const
    {
        ENDRUN_ANY("Can't get determinant for general Matrix object");
        return T(0.0);
    }

    /**
     * @brief Invert general matrix (not defined for general matrix class).
     */
    void InvertMatrix()
    {
        ENDRUN_ANY("Can't invert general Matrix object");
    }
};

/**
 * @brief   General matrix class for storing data in column-major order (similar to C/C++ arrays)
 * @author  S. Heigl & D. A. Hubber, updated by F. Groth
 * @date    12/09/2018
 */
template <int N, typename T = MyFloat> class SquareMatrix : public Matrix<N, N, T>
{
  protected:
    using Matrix<N, N, T>::data;

  public:
    /**
     * @brief default constructor.
     *
     * Initialize all entries to zero.
     */
    SquareMatrix() : Matrix<N, N, T>(){};
    /**
     * @brief constructor.
     *
     * Initialize all entries with given value.
     */
    SquareMatrix(const T value) : Matrix<N, N, T>(value){};
    /**
     * @brief copy constructor.
     */
    SquareMatrix(const Matrix<N, N, T> &other) : Matrix<N, N, T>(other){};

    /**
     * @brief matrix multiplication operator.
     */
    friend SquareMatrix<N, T> operator*(const SquareMatrix<N, T> &mat1, const SquareMatrix<N, T> &mat2)
    {
        SquareMatrix<N, T> product;
        for (int i = 0; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                for (int k = 0; k < N; k++)
                {
                    product(i, j) += mat1(i, k) * mat2(k, j);
                }
            }
        }
        return product;
    }

    /**
     * @brief matrix with vector multiplication operator.
     */
    template <typename T1> friend Vector<N, T1> operator*(const SquareMatrix<N, T> &mat, const Vector<N, T1> &vec)
    {
        Vector<N> result;
        for (int i = 0; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                result[i] += mat(i, j) * vec[j];
            }
        }
        return result;
    }

    /**
     * @brief Return determinant of square matrix.
     */
    T GetDeterminant() const
    {
        if constexpr (N == 1)
        {
            return data[0][0];
        }
        else if constexpr (N == 2)
        {
            return data[0][0] * data[1][1] - data[0][1] * data[1][0];
        }
        else if constexpr (N == 3)
        {
            return data[0][0] * (data[1][1] * data[2][2] - data[2][1] * data[1][2]) -
                   data[0][1] * (data[1][0] * data[2][2] - data[1][2] * data[2][0]) +
                   data[0][2] * (data[1][0] * data[2][1] - data[1][1] * data[2][0]);
        }
        return 0.0; // something went wrong in this case
    }

    /**
     * @brief Invert square matrix for given determinant.
     */
    template <typename T1> void InvertMatrix(T1 determinant)
    {
        T invdet;
        if (fabs(determinant) > small_float)
        {
            invdet = T(1.0) / determinant;
        }
        else
        {
            invdet = T(0.0);
#ifdef DEBUG
            VERBOSE_ALL(5, "Error!  Zero determinant for SquareMatrix (%g,%g)", determinant, small_float);
#endif // DEBUG
            assert(std::isnormal(determinant));
        }

        SquareMatrix<N, T> invMatrix;
        if constexpr (N == 1)
        {
            invMatrix(0, 0) = invdet;
        }
        else if constexpr (N == 2)
        {
            invMatrix(0, 0) = invdet * data[1][1];
            invMatrix(0, 1) = -T(1.0) * invdet * data[0][1];
            invMatrix(1, 0) = -T(1.0) * invdet * data[1][0];
            invMatrix(1, 1) = invdet * data[0][0];
        }
        else if constexpr (N == 3)
        {
            invMatrix(0, 0) = (data[1][1] * data[2][2] - data[2][1] * data[1][2]) * invdet;
            invMatrix(0, 1) = (data[0][2] * data[2][1] - data[0][1] * data[2][2]) * invdet;
            invMatrix(0, 2) = (data[0][1] * data[1][2] - data[0][2] * data[1][1]) * invdet;
            invMatrix(1, 0) = (data[1][2] * data[2][0] - data[1][0] * data[2][2]) * invdet;
            invMatrix(1, 1) = (data[0][0] * data[2][2] - data[0][2] * data[2][0]) * invdet;
            invMatrix(1, 2) = (data[1][0] * data[0][2] - data[0][0] * data[1][2]) * invdet;
            invMatrix(2, 0) = (data[1][0] * data[2][1] - data[2][0] * data[1][1]) * invdet;
            invMatrix(2, 1) = (data[2][0] * data[0][1] - data[0][0] * data[2][1]) * invdet;
            invMatrix(2, 2) = (data[0][0] * data[1][1] - data[1][0] * data[0][1]) * invdet;
        }
        for (int i = 0; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                data[i][j] = invMatrix(i, j);
            }
        }
    }

    /**
     * @brief Invert square matrix.
     */
    void InvertMatrix()
    {
        const T determinant = SquareMatrix<N, T>::GetDeterminant();

        InvertMatrix(determinant);
    }

    /**
     * @brief Return inverse matrix.
     */
    inline SquareMatrix<N, T> GetInverseMatrix()
    {
        SquareMatrix<N, T> inverseMatrix(*this);
        inverseMatrix.InvertMatrix();
        return inverseMatrix;
    }

    /**
     * @brief Return trace (sum of diagonal entries).
     */
    inline T GetTrace() const
    {
        T trace = T(0.0);
        for (int i = 0; i < N; i++)
        {
            trace += data[i][i];
        }
        return trace;
    }

    /**
     * @brief Return transpose of matrix.
     */
    inline SquareMatrix<N, T> GetTranspose() const
    {
        SquareMatrix<N, T> transpose;
        for (int i = 0; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                transpose(j, i) = data[i][j];
            }
        }
        return transpose;
    }

    /**
     * @brief Return inverse matrix for given square matrix.
     */
    inline static SquareMatrix<N, T> GetInverseMatrixFromMatrix(const SquareMatrix<N, T> matrix)
    {
        SquareMatrix<N, T> inverseMatrix(matrix);
        inverseMatrix.InvertMatrix();
        return inverseMatrix;
    }

    /**
     * @brief Return identity matrix.
     */
    static inline SquareMatrix<N, T> GenerateIdentitySquareMatrix()
    {
        SquareMatrix<N, T> identityMatrix;
        for (int i = 0; i < N; i++)
        {
            identityMatrix(i, i) = T(1.0);
        }
        return identityMatrix;
    }

    /**
     * @brief static function to generate random matrix.
     */
    static inline SquareMatrix<N, T> GenerateRandomMatrix()
    {
        SquareMatrix<N, T> randMatrix;
        for (int i = 0; i < N; i++)
        {
            for (int j = 0; j < N; j++)
            {
                randMatrix(i, j) = T(rand() % RAND_MAX) / T(RAND_MAX);
            }
        }
        return randMatrix;
    }

    /**
     * @brief Return true if condition number is reasonable, invert Matrix in the process.
     */
    template <typename T1> bool CheckConditionNumberAndInvertMatrix(T1 determinant)
    {
        MyAtLeastDouble sqdConditionNumber = GetConditionNumberAndInvertMatrix(determinant);

        return (sqdConditionNumber < 1.0e4 && fabs(sqdConditionNumber) != 0);
    }

    /**
     * @brief Return condition number, invert Matrix in the process.
     */
    template <typename T1> MyAtLeastDouble GetConditionNumberAndInvertMatrix(T1 determinant)
    {
        // save the original matrix for checking the accuracy later
        SquareMatrix MatrixCopy(*this);

        // The Matrix inversion checks if the determinant is a normal number and not too small
        // and set it to zero in case
        this->InvertMatrix(determinant);

        // check the accuracy of the integral gradients using the square condition number
        // as for MFM
        MyAtLeastDouble modMatrix = 0.0;
        MyAtLeastDouble modMatrixCopy = 0.0;
        for (int k = 0; k < NUMDIMS; ++k)
        {
            for (int kk = 0; kk < NUMDIMS; ++kk)
            {
                modMatrix += (*this)(k, kk) * (*this)(k, kk);
                modMatrixCopy += MatrixCopy(k, kk) * MatrixCopy(k, kk);
            }
        }
        MyAtLeastDouble sqdConditionNumber = modMatrix * modMatrixCopy / (MyAtLeastDouble)(NUMDIMS * NUMDIMS);

        return sqdConditionNumber;
    }
};

/**
 * @brief   Specialised child matrix class for rotation operations on vectors only.
 * @author  S. Heigl & D. A. Hubber, updated by F. Groth
 * @date    12/09/2018
 */
template <int ndim, typename T = MyFloat> class RotationMatrix : public SquareMatrix<ndim, T>
{
  protected:
    using Matrix<ndim, ndim, T>::data;

  public:
    /**
     * @brief default constructor.
     *
     * Initialize all entries to zero.
     */
    RotationMatrix() : SquareMatrix<ndim, T>(){};
    /**
     * @brief constructor.
     *
     * Initialize all entries with given value.
     */
    RotationMatrix(const T value) : SquareMatrix<ndim, T>(value){};
    /**
     * @brief copy constructor.
     */
    RotationMatrix(const SquareMatrix<ndim, T> &other) : SquareMatrix<ndim, T>(other){};

    /**
     * @brief matrix with fluid vector multiplication operator.
     */
    template <typename T1> FluidVector<ndim, T1> operator*(const FluidVector<ndim, T1> &fvOrig) const
    {
        FluidVector<ndim> fv(fvOrig);
        for (int k = 0; k < ndim; k++)
        {
            fv[k] = T(0.0);
        }
        for (int i = 0; i < ndim; i++)
        {
            for (int j = 0; j < ndim; j++)
            {
                fv[i] += data[i][j] * fvOrig[j];
            }
        }
#ifdef MAGNETIC
        const int ibx = ndim + 2;
        for (int k = ibx; k < ibx + 3; k++)
        {
            fv[k] = T(0.0);
        }
        // fv[6] = T(0.0);
        for (int i = 0; i < 3; i++)
        {
            for (int j = 0; j < 3; j++)
            {
                fv[ibx + i] += data[i][j] * fvOrig[ibx + j];
            }
        }
#endif // MAGNETIC
        return fv;
    }

    /**
     * @brief Return transpose of matrix.
     */
    inline RotationMatrix<ndim, T> GetTranspose() const
    {
        RotationMatrix<ndim, T> transpose;
        for (int i = 0; i < ndim; i++)
        {
            for (int j = 0; j < ndim; j++)
            {
                transpose(j, i) = data[i][j];
            }
        }
        return transpose;
    }

    /**
     * @brief Return inverse matrix.
     */
    inline RotationMatrix<ndim, T> GetInverseMatrix() const
    {
        return RotationMatrix<ndim, T>::GetTranspose();
    }

    /**
     * @brief Create rotation matrix to rotate in direction of given vector.
     */
    inline static RotationMatrix<1, T> GetRotationMatrixFromVector(const Vector<1> &v)
    {
        assert(std::isnormal(v.GetMagnitudeSquared()));
        RotationMatrix<1, T> mat;
        mat(0, 0) = v[0];
        return mat;
    }

    /**
     * @brief Create rotation matrix to rotate in direction of given vector.
     */
    inline static RotationMatrix<2, T> GetRotationMatrixFromVector(const Vector<2> &v)
    {
        assert(std::isnormal(v.GetMagnitudeSquared()));
        RotationMatrix<2, T> mat;
        mat(0, 0) = v[0];
        mat(0, 1) = -v[1];
        mat(1, 0) = v[1];
        mat(1, 1) = v[0];
        return mat;
    }

    /**
     * @brief Create rotation matrix to rotate in direction of given vector.
     */
    inline static RotationMatrix<3, T> GetRotationMatrixFromVector(const Vector<3> &v)
    {
        assert(std::isnormal(v.GetMagnitudeSquared()));
        RotationMatrix<3, T> mat;
        const T radphi = sqrt(v[0] * v[0] + v[1] * v[1]);
        T cosphi;
        T sinphi;
        if (radphi == T(0.0))
        {
            cosphi = T(1.0);
            sinphi = T(0.0);
        }
        else
        {
            cosphi = v[0] / radphi;
            sinphi = v[1] / radphi;
        }
        mat(0, 0) = radphi * cosphi;
        mat(0, 1) = -sinphi;
        mat(0, 2) = -v[2] * cosphi;
        mat(1, 0) = radphi * sinphi;
        mat(1, 1) = cosphi;
        mat(1, 2) = -v[2] * sinphi;
        mat(2, 0) = v[2];
        mat(2, 1) = T(0.0);
        mat(2, 2) = radphi;
        return mat;
    }

    /**
     * @brief Create inverse rotation matrix to rotate in direction of given vector.
     */
    inline static RotationMatrix<1, T> GetInverseRotationMatrixFromVector(const Vector<1> &v)
    {
        assert(std::isnormal(v.GetMagnitudeSquared()));
        RotationMatrix<1, T> mat;
        mat(0, 0) = v[0];
        return mat;
    }

    /**
     * @brief Create inverse rotation matrix to rotate in direction of given vector.
     */
    inline static RotationMatrix<2, T> GetInverseRotationMatrixFromVector(const Vector<2> &v)
    {
        assert(std::isnormal(v.GetMagnitudeSquared()));
        RotationMatrix<2, T> mat;
        mat(0, 0) = v[0];
        mat(0, 1) = v[1];
        mat(1, 0) = -v[1];
        mat(1, 1) = v[0];
        return mat;
    }

    /**
     * @brief Create inverse rotation matrix to rotate in direction of given vector.
     */
    inline static RotationMatrix<3, T> GetInverseRotationMatrixFromVector(const Vector<3> &v)
    {
        assert(std::isnormal(v.GetMagnitudeSquared()));
        RotationMatrix<3, T> mat;
        const T radphi = sqrt(v[0] * v[0] + v[1] * v[1]);
        T cosphi;
        T sinphi;
        if (radphi == T(0.0))
        {
            cosphi = T(1.0);
            sinphi = T(0.0);
        }
        else
        {
            cosphi = v[0] / radphi;
            sinphi = v[1] / radphi;
        }
        mat(0, 0) = radphi * cosphi;
        mat(0, 1) = radphi * sinphi;
        mat(0, 2) = v[2];
        mat(1, 0) = -sinphi;
        mat(1, 1) = cosphi;
        mat(1, 2) = T(0.0);
        mat(2, 0) = -v[2] * cosphi;
        mat(2, 1) = -v[2] * sinphi;
        mat(2, 2) = radphi;
        return mat;
    }
};

/**
 * @brief   Symmetric matrix class for storing data
 * @author  F. Groth
 * @date    02/2025
 */
template <int N, typename T = MyFloat>
class SymmetricMatrix // this is not a derived class, as we store the data in a different way!
{
  protected:
    T data[N * (N + 1) / 2]; ///< Matrix data, stored in compressed way to optimize memory
    // store the lower half of the matrix:
    // 0  X  X
    // 1  2  X
    // 3  4  5
    // N*(N+1)/2-1 X   ..  X   X
    // ...
    // N           N+1 .. 2N-2 X
    // 0           1   ..  N-2 N-1
    // The values indicated by X can be deduced from the lower half of the matrix.

  private:
    inline int get_index_smaller_first(int i, int j) const
    {
        return j * (j + 1) / 2 + i;
    }

    /**
     * @brief helper function to get the index.
     */
    inline int get_index(int i, int j) const
    {
        if (i <= j)
        {
            return get_index_smaller_first(i, j);
        }
        else
        {
            return get_index_smaller_first(j, i);
        }
    }

  public:
    /**
     * @brief default constructor.
     *
     * Initialize all entries to zero.
     */
    SymmetricMatrix()
    {
        for (int i = 0; i < N * (N + 1) / 2; ++i)
        {
            data[i] = T(0.0);
        }
    };

    /**
     * @brief constructor based on SquareMatrix.
     *
     * Check that SquareMatrix is indeed symmetric and then initialize.
     */
    template <typename T1> SymmetricMatrix(const SquareMatrix<N, T1> &other)
    {
        for (int i = 0; i < N; ++i)
        {
            for (int j = 0; j <= i; ++j)
            {
                // check that the other matrix is also a symmetric matrix:
                assert(other(i, j) == other(j, i));
                // now the value can be set:
                data[get_index_smaller_first(j, i)] = T(other(i, j));
            }
        }
    };

    /**
     * @brief constructor.
     *
     * Initialize all entries with given value.
     */
    template <typename T1> SymmetricMatrix(const T1 value)
    {
        for (int i = 0; i < N * (N + 1) / 2; ++i)
        {
            data[i] = T(value);
        }
    };

    /**
     * @brief static function to generate random matrix.
     */
    static inline SymmetricMatrix<N, T> GenerateRandomMatrix()
    {
        SymmetricMatrix<N, T> randMatrix;
        for (int i = 0; i < N * (N + 1) / 2; ++i)
        {
            randMatrix(i) = T(rand() % RAND_MAX) / T(RAND_MAX);
        }
        return randMatrix;
    }

    /**
     * @brief operator to set all entries to given value.
     */
    template <typename T1> SymmetricMatrix<N, T> operator=(const T1 value)
    {
        assert(std::isfinite(value));
        for (int i = 0; i < N * (N + 1) / 2; ++i)
        {
            data[i] = T(value);
        }
        return *this;
    }

    // matrix multiplication operator no defined in this case as not required.
    // It would require to return a square matrix, as symmetric matrices do not generally commute.

    /**
     * @brief matrix with vector multiplication operator.
     */
    template <typename T2> Vector<N> operator*(const Vector<N, T2> &vec)
    {
        Vector<N, T2> result;
        for (int i = 0; i < N; ++i)
        {
            for (int j = 0; j < N; ++j)
            {
                result[i] += data[get_index(i, j)] * vec[j];
            }
        }
        return result;
    }

    /**
     * @brief operator to set all entries to given value.
     */
    template <typename T1> SymmetricMatrix<N, T> operator+=(const SymmetricMatrix<N, T1> &other)
    {
        for (int i = 0; i < N * (N + 1) / 2; ++i)
        {
            data[i] += T(other(i));
        }
        return *this;
    }

    /**
     * @brief operator to access element at given indices.
     */
    T &operator()(const int rindex, const int cindex)
    {
        assert(rindex >= 0 && rindex < N);
        assert(cindex >= 0 && cindex < N);
        return data[get_index(rindex, cindex)];
    }

    /**
     * @brief operator to access element at given indices.
     */
    const T &operator()(const int rindex, const int cindex) const
    {
        assert(rindex >= 0 && rindex < N);
        assert(cindex >= 0 && cindex < N);
        return data[get_index(rindex, cindex)];
    }

    /**
     * @brief operator to access element at given flattened (single) index.
     */
    T &operator()(const int index)
    {
        assert(index >= 0 && index < N * (N + 1) / 2);
        return data[index];
    }

    /**
     * @brief operator to access element at given flattened (single) index.
     */
    const T &operator()(const int index) const
    {
        assert(index >= 0 && index < N * (N + 1) / 2);
        return data[index];
    }

    /**
     * @brief Return determinant of SymmetricMatrix.
     */
    T GetDeterminant() const
    {
        if constexpr (N == 1)
        {
            return data[0];
        }
        else if constexpr (N == 2)
        {
            return data[0] * data[2] - data[1] * data[1];
        }
        else if constexpr (N == 3)
        {
            return data[0] * (data[2] * data[5] - data[4] * data[4]) -
                   data[1] * (data[1] * data[5] - 2 * data[4] * data[3]) +
                   data[3] * (/*first term moved inside previous bracket*/ -data[2] * data[3]);
        }
        return 0.0; // something went wrong in this case
    }

    /**
     * @brief Invert SymmetricMatrix for given determinant.
     */
    template <typename T1> void InvertMatrix(T1 determinant)
    {
        T1 invdet;
        if (fabs(determinant) > small_float)
        {
            invdet = T1(1.0) / determinant;
        }
        else
        {
            invdet = T(0.0);
#ifdef DEBUG
            VERBOSE_ALL(5, "Error!  Zero determinant for SymmetricMatrix (%g,%g)", determinant, small_float);
#endif // DEBUG
       // exit(0);
            assert(std::isnormal(determinant));
        }

        SymmetricMatrix<N, T> invMatrix;
        if constexpr (N == 1)
        {
            invMatrix(0) = invdet;
        }
        else if constexpr (N == 2)
        {
            invMatrix(0) = invdet * data[2];
            invMatrix(1 /*0,1*/) = -invdet * data[1];
            invMatrix(2 /*1,1*/) = invdet * data[0];
        }
        else if constexpr (N == 3)
        {
            invMatrix(0 /*0, 0*/) = (data[2] * data[5] - data[4] * data[4]) * invdet;
            invMatrix(1 /*0, 1*/) = (data[3] * data[4] - data[1] * data[5]) * invdet;
            invMatrix(2 /*1, 1*/) = (data[0] * data[5] - data[3] * data[3]) * invdet;
            invMatrix(3 /*0, 2*/) = (data[1] * data[4] - data[3] * data[2]) * invdet;
            invMatrix(4 /*1, 2*/) = (data[1] * data[3] - data[0] * data[4]) * invdet;
            invMatrix(5 /*2, 2*/) = (data[0] * data[2] - data[1] * data[1]) * invdet;
        }
        for (int i = 0; i < N * (N + 1) / 2; ++i)
        {
            data[i] = invMatrix(i);
        }
    }

    /**
     * @brief Invert SymmetricMatrix.
     */
    void InvertMatrix()
    {
        const T determinant = SymmetricMatrix<N, T>::GetDeterminant();

        InvertMatrix(determinant);
    }

    /**
     * @brief Return inverse matrix.
     */
    inline SymmetricMatrix<N, T> GetInverseMatrix()
    {
        SymmetricMatrix<N, T> inverseMatrix(*this);
        inverseMatrix.InvertMatrix();
        return inverseMatrix;
    }

    /**
     * @brief Return trace (sum of diagonal entries).
     */
    inline T GetTrace() const
    {
        T trace = T(0.0);
        for (int i = 0; i < N; ++i)
        {
            trace += data[i * (i + 1) / 2];
        }
        return trace;
    }

    /**
     * @brief Return transpose of matrix, which in this case equals the matrix itself.
     */
    inline SymmetricMatrix<N, T> GetTranspose() const
    {
        return *this;
    }

    /**
     * @brief Return true if condition number is reasonable, invert Matrix in the process.
     */
    template <typename T1> bool CheckConditionNumberAndInvertMatrix(T1 determinant)
    {
        MyAtLeastDouble sqdConditionNumber = GetConditionNumberAndInvertMatrix(determinant);

        return (sqdConditionNumber < 1.0e4 && fabs(sqdConditionNumber) != 0);
    }

    /**
     * @brief Return condition number, invert Matrix in the process.
     */
    template <typename T1> MyAtLeastDouble GetConditionNumberAndInvertMatrix(T1 determinant)
    {
        // save the original matrix for checking the accuracy later
        SymmetricMatrix MatrixCopy(*this);

        // The Matrix inversion checks if the determinant is a normal number and not too small
        // and set it to zero in case
        this->InvertMatrix(determinant);

        // check the accuracy of the integral gradients using the square condition number
        // as for MFM
        MyAtLeastDouble modMatrix = 0.0;
        MyAtLeastDouble modMatrixCopy = 0.0;
        for (int k = 0; k < NUMDIMS; ++k)
        {
            // on-center elements are counted only once
            modMatrix += (*this)(get_index_smaller_first(k, k)) * (*this)(get_index_smaller_first(k, k));
            modMatrixCopy += MatrixCopy(get_index_smaller_first(k, k)) * MatrixCopy(get_index_smaller_first(k, k));
            for (int kk = 0; kk < k; ++kk)
            {
                // off-diagonal elements are counted twice (lower and upper half of the matrix)
                modMatrix += 2 * (*this)(get_index_smaller_first(kk, k)) * (*this)(get_index_smaller_first(kk, k));
                modMatrixCopy +=
                    2 * MatrixCopy(get_index_smaller_first(kk, k)) * MatrixCopy(get_index_smaller_first(kk, k));
            }
        }
        MyAtLeastDouble sqdConditionNumber = modMatrix * modMatrixCopy / (MyAtLeastDouble)(NUMDIMS * NUMDIMS);

        return sqdConditionNumber;
    }
#ifdef ACC
    T *get_raw()
    {
        return data;
    }
#endif
};

#ifdef ACC
#define SYMMETRIC_GET_INDEX_SMALLER_FIRST(i, j) j *(j + 1) / 2 + i
#define SYMMETRIC_INDEX(i, j)                                                                                          \
    ((i <= j) ? SYMMETRIC_GET_INDEX_SMALLER_FIRST(i, j) : SYMMETRIC_GET_INDEX_SMALLER_FIRST(j, i))
#endif

} // namespace OpenGadget3

//-------------------------------------------------------------------------------------------------
#endif // _OPENGADGET3_MATRIX_HPP_
