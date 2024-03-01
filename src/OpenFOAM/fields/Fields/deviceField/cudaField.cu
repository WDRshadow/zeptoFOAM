/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2015-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

// ************************************************************************* //

#include "cudaField.H"
#include "kernels.H"
#include "zero.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaNegate
(
    const int            size,
          double * const fld
)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < size*nComps)
    {
        fld[i] = -fld[i];
    }
}

template<int nComps>
__global__
void cudaComputeDot
(
    const int            size,
    const double * const fldX,
    const double * const fldY,
          double * const result
)
{
    __shared__ double temp[NUM_THREADS_PER_BLOCK];
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    int celliLoc = threadIdx.x;
    temp[celliLoc] = 0.0;
    if (celli < size*nComps)
    {
        temp[celliLoc] = fldX[celli]*fldY[celli];

        __syncthreads();

        if (celliLoc == 0)
        {
            double sum = 0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                sum += temp[iThread];
            }
            atomicAdd(result, sum);
        }
    }
}

template<int nComps>
__global__
void cudaComputeAxpy
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size*nComps)
    {
        fldY[celli] += alpha*fldX[celli];
    }
}

template<int nComps>
__global__
void cudaComputeAypx
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size*nComps)
    {
        fldY[celli] *= beta;
        fldY[celli] += fldX[celli];
    }
}

template<int nComps>
__global__
void cudaExtractComponent
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
)
{
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        dest[celli] = src[nComps*celli + direction];
    }
}

template<int nComps>
__global__
void cudaReplaceComponent
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
)
{
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        dest[nComps*celli + direction] = src[celli];
    }
}

template<int nComps>
__global__
void cudaReplaceComponent
(
    const int            direction,
    const int            size,
    const double         value,
          double * const dest
)
{
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        dest[nComps*celli + direction] = value;
    }
}

template<int nComps>
__global__
void cudaComputeNormL1
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    __shared__ double temp[NUM_THREADS_PER_BLOCK];
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    int celliLoc = threadIdx.x;
    temp[celliLoc] = 0.0;
    if (celli < size*nComps)
    {
        temp[celliLoc] = fabs(fld[celli]);

        __syncthreads();

        if (celliLoc == 0)
        {
            double sum = 0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                sum += temp[iThread];
            }
            atomicAdd(result, sum);
        }
    }
}

template<int nComps>
__global__
void cudaComputeSum
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    __shared__ double temp[NUM_THREADS_PER_BLOCK*nComps];
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    int celliLoc = threadIdx.x;
    temp[celliLoc] = 0.0;
    if (celli < size)
    {
        for (int cmpt=0; cmpt < nComps; ++cmpt)
            temp[celliLoc*nComps+cmpt] = fld[celli*nComps+cmpt];
        __syncthreads();
        if (celliLoc == 0)
        {
            double sum[nComps];
            for (int cmpt=0; cmpt < nComps; ++cmpt)
                sum[cmpt] = 0.0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                for (int cmpt=0; cmpt < nComps; ++cmpt)
                    sum[cmpt] += temp[iThread*nComps+cmpt];
            }
            for (int cmpt=0; cmpt < nComps; ++cmpt)
            {
                atomicAdd(&result[cmpt], sum[cmpt]);
            }
        }
    }
}

template<int nComps>
__global__
void cudaComputeAverage
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    __shared__ double temp[NUM_THREADS_PER_BLOCK*nComps];
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    int celliLoc = threadIdx.x;
    temp[celliLoc] = 0.0;
    if (celli < size)
    {
        for (int cmpt=0; cmpt < nComps; ++cmpt)
            temp[celliLoc*nComps+cmpt] = fld[celli*nComps+cmpt];
        __syncthreads();
        if (celliLoc == 0)
        {
            double sum[nComps];
            for (int cmpt=0; cmpt < nComps; ++cmpt)
                sum[cmpt] = 0.0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                for (int cmpt=0; cmpt < nComps; ++cmpt)
                    sum[cmpt] += temp[iThread*nComps+cmpt];
            }
            for (int cmpt=0; cmpt < nComps; ++cmpt)
            {
                sum[cmpt] /= size;
                atomicAdd(&result[cmpt], sum[cmpt]);
            }
        }
    }
}

template<int nComps>
__global__
void cudaComputeReciprocal
(
    const int            size,
           double * const fld
)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < size*nComps)
    {
        fld[i] = 1.0 / (fld[i] + 1.e-20);
    }
}

template <int nComps>
__global__
void cudaComputeUnarySumField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size*nComps)
    {
        result[celli] += fld[celli];
    }
}

template <int nComps>
__global__
void cudaComputeUnarySubtractionField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size*nComps)
    {
        result[celli] -= fld[celli];
    }
}

template<int nComps>
__global__
void cudaComputeUnaryProductField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt + celli*nComps] *= fld[celli];
        }
    }
}

template<int nComps>
__global__
void cudaComputeUnaryDivisionField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt + celli*nComps] /= fld[celli];
        }
    }

}

template<int nComps>
__global__
void cudaComputeOffset
(
    const int            size,
    const double * const offset,
          double * const result
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt + nComps*celli] += offset[cmpt];
        }
    }
}

template <int nComps>
__global__
void cudacomputeScaling
(
    const int            size,
    const double         scalingFactor,
          double * const result
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size*nComps)
    {
        result[celli] *= scalingFactor;
    }
}

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::cudaField<Type>::negate()
{
    const label nComps = pTraits<Type>::nComponents;
    int numBlocks = (this->size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaNegate<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        reinterpret_cast<double*>(this->data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

//- Perform dot product between two fields
template<class Type>
double Foam::cudaField<Type>::dot(const cudaField<Type>& fld) const
{
    const label nComps = pTraits<Type>::nComponents;
    scalar result = 0;
    cudaField<scalar> temp(1);
    temp.copyIn(&result);
    const double* fldX = reinterpret_cast<const double*>(this->cdata());
    const double* fldY = reinterpret_cast<const double*>(fld.cdata());
    double* resultPtr = reinterpret_cast<double*>(temp.data());
    int numBlocks = (fld.size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return result;
    cudaComputeDot<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        fldX,
        fldY,
        resultPtr
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    temp.copyOut(&result);
    return result;
}

// y = alpha * x + y
template<class Type>
void Foam::cudaField<Type>::axpy(const scalar alpha, const cudaField<Type>& x)
{
    const label nComps = pTraits<Type>::nComponents;
    const double* fldX = reinterpret_cast<const double*>(x.cdata());
    double* fldY = reinterpret_cast<double*>(this->data());
    int numBlocks = (this->size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeAxpy<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        alpha,
        fldX,
        fldY
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    return;
}

// y = x + beta * y
template<class Type>
void Foam::cudaField<Type>::aypx(const scalar beta, const cudaField<Type>& x)
{
    const label nComps = pTraits<Type>::nComponents;
    int numBlocks = (this->size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeAypx<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        beta,
        reinterpret_cast<const double*>(x.cdata()),
        reinterpret_cast<double*>(this->data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    return;
}

//- Return a component field of the field
template<class Type>
Foam::tmp<Foam::cudaField<typename Foam::cudaField<Type>::cmptType>>
Foam::cudaField<Type>::component(const label direction) const
{
    const label nComps = pTraits<Type>::nComponents;
    auto tres = tmp<cudaField<cmptType>>::New(this->size());
    const double* src = reinterpret_cast<const double*>(this->cdata());
    double* dest = reinterpret_cast<double*>(tres.ref().data());
    int numBlocks = (this->size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return tres;
    cudaExtractComponent<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        direction,
        this->size(),
        src,
        dest
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    return tres;
}

//- Replace a component of the field with field
template<class Type>
void Foam::cudaField<Type>::replace
(
    const label direction,
    const cudaField<typename Foam::cudaField<Type>::cmptType>&fldCmpt
)
{
    const label nComps = pTraits<Type>::nComponents;
    const double* src = reinterpret_cast<const double*>(fldCmpt.cdata());
    double* dest = reinterpret_cast<double*>(this->data());
    int numBlocks = (this->size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaReplaceComponent<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        direction,
        this->size(),
        src,
        dest
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<class Type>
void Foam::cudaField<Type>::replace
(
    const label direction,
    const scalar value
)
{
    const label nComps = pTraits<Type>::nComponents;
    int numBlocks = (this->size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaReplaceComponent<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        direction,
        this->size(),
        value,
        reinterpret_cast<double*>(this->data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

//- Replace a component of the field with field
template<class Type>
void Foam::cudaField<Type>::replace
(
    const label direction,
    const tmp<cudaField<typename Foam::cudaField<Type>::cmptType>> tfldCmpt
)
{
    this->replace(direction, tfldCmpt.ref());
}

// Return the L1 norm of the field
template<class Type>
Foam::scalar Foam::cudaField<Type>::normL1() const
{
    const label nComps = pTraits<Type>::nComponents;
    scalar result = 0;
    cudaField<scalar> temp(1);
    temp.copyIn(&result);
    const double* fld = reinterpret_cast<const double*>(this->cdata());
    double* resultPtr = reinterpret_cast<double*>(temp.data());
    int numBlocks = (this->size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return result;
    cudaComputeNormL1<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        fld,
        resultPtr
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    temp.copyOut(&result);
    return result;
}

// Return the average of the field elements
template<class Type>
Type Foam::cudaField<Type>::average() const
{
    const label nComps = pTraits<Type>::nComponents;
    Type result = Zero;
    cudaField<Type> temp(1);
    temp.copyIn(&result);
    const double* fld = reinterpret_cast<const double*>(this->cdata());
    double* resultPtr = reinterpret_cast<double*>(temp.data());
    int numBlocks = (this->size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return result;
    cudaComputeAverage<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        fld,
        resultPtr
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    temp.copyOut(&result);
    return result;
}

// Return the sum of the field elements
template<class Type>
Type Foam::cudaField<Type>::sum() const
{
    const label nComps = pTraits<Type>::nComponents;
    Type result = Zero;
    cudaField<Type> temp(1);
    temp.copyIn(&result);
    const double* fld = reinterpret_cast<const double*>(this->cdata());
    double* resultPtr = reinterpret_cast<double*>(temp.data());
    int numBlocks = (this->size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return result;
    cudaComputeSum<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        fld,
        resultPtr
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    temp.copyOut(&result);
    return result;
}

//- Returns reciprocal of the field
template<class Type>
void Foam::cudaField<Type>::reciprocal()
{
    const label nComps = pTraits<Type>::nComponents;
    int numBlocks = (this->size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeReciprocal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        reinterpret_cast<scalar*>(this->data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

//- Copies data from one field to another already initialized
template<class Type>
void Foam::cudaField<Type>::operator=(const cudaField<Type>& fld)
{
    cudaList<Type>::operator=(fld);
}

//- Copies a constant value to the whole field
template<class Type>
void Foam::cudaField<Type>::operator=(const Type& value)
{
    cudaList<Type>::operator=(value);
}

//- Sums a field to field
template<class Type>
void Foam::cudaField<Type>::operator+=(const cudaField<Type>& fld)
{
    const label nComps = pTraits<Type>::nComponents;
    const double* fldPtr = reinterpret_cast<const double*>(fld.cdata());
    double* result = reinterpret_cast<double*>(this->data());
    int numBlocks = (this->size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeUnarySumField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        fldPtr,
        result
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

//- Sums a tmp field to field
template<class Type>
void Foam::cudaField<Type>::operator+=(const tmp<cudaField<Type>>& fld)
{
    this->operator+=(fld.ref());
}

//- Subtracts a field from field
template<class Type>
void Foam::cudaField<Type>::operator-=(const cudaField<Type>& fld)
{
    const label nComps = pTraits<Type>::nComponents;
    const double* fldPtr = reinterpret_cast<const double*>(fld.cdata());
    double* result = reinterpret_cast<double*>(this->data());
    int numBlocks = (this->size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeUnarySubtractionField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        fldPtr,
        result
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

//- Subtracts a tmp field from field
template<class Type>
void Foam::cudaField<Type>::operator-=(const tmp<cudaField<Type>>& fld)
{
    this->operator-=(fld.ref());
}

//- Multiplies a field with field
template<class Type>
void Foam::cudaField<Type>::operator*=(const cudaField<scalar>& fld)
{
    const label nComps = pTraits<Type>::nComponents;
    const double* fldPtr = reinterpret_cast<const double*>(fld.cdata());
    double* result = reinterpret_cast<double*>(this->data());
    int numBlocks = (this->size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeUnaryProductField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        fldPtr,
        result
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

//- Multiplies a tmp field with field
template<class Type>
void Foam::cudaField<Type>::operator*=(const tmp<cudaField<scalar>>& fld)
{
    this->operator*=(fld.ref());
}

//- Divides field by a field
template<class Type>
void Foam::cudaField<Type>::operator/=(const cudaField<scalar>& fld)
{
    const label nComps = pTraits<Type>::nComponents;
    const double* fldPtr = reinterpret_cast<const double*>(fld.cdata());
    double* result = reinterpret_cast<double*>(this->data());
    int numBlocks = (this->size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeUnaryDivisionField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        fldPtr,
        result
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

//- Divides field by a tmp field
template<class Type>
void Foam::cudaField<Type>::operator/=(const tmp<cudaField<scalar>>& fld)
{
    this->operator/=(fld.ref());
}

//- Sums a scalar value to field
template<class Type>
void Foam::cudaField<Type>::operator+=(const Type& value)
{
    const label nComps = pTraits<Type>::nComponents;
    const double * const offset = reinterpret_cast<const double*>(&value);
    double * const result = reinterpret_cast<double*>(this->data());
    int numBlocks = (this->size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeOffset<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        offset,
        result
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

//- Subtracts a scalar value to field
template<class Type>
void Foam::cudaField<Type>::operator-=(const Type& value)
{
    this->operator+=(-value);
}

//- Multiplies field by a scalar value
template<class Type>
void Foam::cudaField<Type>::operator*=(const scalar& value)
{
    const label nComps = pTraits<Type>::nComponents;
    const double scalingFactor = static_cast<double>(value);
    double*  result = reinterpret_cast<double*>(this->data());
    int numBlocks = (this->size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudacomputeScaling<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        scalingFactor,
        result
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

//- Divides field by a scalar value
template<class Type>
void Foam::cudaField<Type>::operator/=(const scalar& value)
{
    this->operator*=(1.0/value);
}


// * * * * * * * * * * * * * * * Global Operators  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::cudaField<Type>> Foam::operator-
(
    cudaField<Type>& tA
)
{
    const label nComps = pTraits<Type>::nComponents;
    label numBlocks = (tA.size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return tA;
    
    cudaNegate<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        tA.size(),
        reinterpret_cast<scalar*>(tA.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();

    return tA;
}

template<class Type>
Foam::tmp<Foam::cudaField<Type>> Foam::operator+
(
    const cudaField<Type>& tA,
    const cudaField<Type>& tB
)
{
    tmp<cudaField<Type>> tC = tA.clone();
    tC.ref() += tB;
    return tC;
}

template<class Type>
Foam::tmp<Foam::cudaField<Type>> Foam::operator-
(
    const cudaField<Type>& tA,
    const cudaField<Type>& tB
)
{
    tmp<cudaField<Type>> tC = tA.clone();
    tC.ref() -= tB;
    return tC;
}

template<class Type>
Foam::tmp<Foam::cudaField<Type>> Foam::operator*
(
    const cudaField<Type>& tA,
    const cudaField<scalar>& tB
)
{
    tmp<cudaField<Type>> tC = tA.clone();
    tC.ref() *= tB;
    return tC;
}

template<class Type>
Foam::tmp<Foam::cudaField<Type>> Foam::operator/
(
    const cudaField<Type>& tA,
    const cudaField<scalar>& tB
)
{
    tmp<cudaField<Type>> tC = tA.clone();
    tC.ref() /= tB;
    return tC;
}

// * * * * * * * * * * * * * * * Ostream Operator  * * * * * * * * * * * * * //
template<class Type>
Foam::Ostream& Foam::operator<<(Ostream& os, const cudaField<Type>& f)
{
    os  << static_cast<const cudaList<Type>&>(f);
    return os;
}


template<class Type>
Foam::Ostream& Foam::operator<<(Ostream& os, const tmp<cudaField<Type>>& tf)
{
    os  << tf();
    tf.clear();
    return os;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// #include "FieldFunctions.C"

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::cudaField<Foam::scalar>;
template class Foam::cudaField<Foam::vector>;
template class Foam::cudaField<Foam::tensor>;

#define makeFieldUnaryGlobalOperator(deviceField, TypeA, Op)                  \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        Foam::deviceField<Foam::TypeA>& tA                                    \
    );

#define makeFieldGlobalOperator(deviceField, TypeA, TypeB, Op)                \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        const Foam::deviceField<Foam::TypeA>& tA,                             \
        const Foam::deviceField<Foam::TypeB>& tB                              \
    );

template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::tmp<Foam::cudaField<Foam::scalar>>& tf);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::tmp<Foam::cudaField<Foam::vector>>& tf);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::tmp<Foam::cudaField<Foam::tensor>>& tf);

template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::cudaField<Foam::scalar>& f);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::cudaField<Foam::vector>& f);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::cudaField<Foam::tensor>& f);

makeFieldUnaryGlobalOperator(cudaField, scalar, -)
makeFieldUnaryGlobalOperator(cudaField, vector, -)
makeFieldUnaryGlobalOperator(cudaField, tensor, -)

makeFieldGlobalOperator(cudaField, scalar, scalar, +)
makeFieldGlobalOperator(cudaField, vector, vector, +)
makeFieldGlobalOperator(cudaField, tensor, tensor, +)

makeFieldGlobalOperator(cudaField, scalar, scalar, -)
makeFieldGlobalOperator(cudaField, vector, vector, -)
makeFieldGlobalOperator(cudaField, tensor, tensor, -)

makeFieldGlobalOperator(cudaField, scalar, scalar, *)
makeFieldGlobalOperator(cudaField, vector, scalar, *)
makeFieldGlobalOperator(cudaField, tensor, scalar, *)

makeFieldGlobalOperator(cudaField, scalar, scalar, /)
makeFieldGlobalOperator(cudaField, vector, scalar, /)
makeFieldGlobalOperator(cudaField, tensor, scalar, /)


// ************************************************************************* //
