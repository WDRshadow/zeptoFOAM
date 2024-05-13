/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

#include "kernels.H"
#include "deviceField.H"
#include "deviceFvMatrix.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaSetReference
(
    const int celli,
    const double * value,
          double * const source,
          double * const diag
)
{
    for (int iComp=0; iComp<nComps; ++iComp)
    {
        source[iComp + celli*nComps] += diag[celli]*value[iComp];
    }
    diag[celli] += diag[celli];
}

__global__
void cudaAddBoundaryDiagToInternalField
(
    const int beginFace,
    const int size,
    const int * const owner,
    const double * const internalCoeffs,
          double * const diag
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < size)
    {
        atomicAdd(&diag[owner[facei + beginFace]], internalCoeffs[facei]);
    }
}

template<int nComps>
__global__
void cudaAddCmptAvBoundaryDiagToInternalField
(
    const int beginFace,
    const int size,
    const int * const owner,
    const double * const internalCoeffs,
          double * const diag
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < size)
    {
        double cmptAv = 0.0;
        for(int iComp = 0; iComp < nComps; ++iComp)
        {
            cmptAv += internalCoeffs[iComp + facei*nComps];
        }
        cmptAv /= nComps;
        atomicAdd(&diag[owner[facei + beginFace]], cmptAv);
    }
}

template <int nComps>
__global__
void cudaAddToSource
(
    const int beginFace,
    const int size,
    const int * const owner,
    const double * const pbc,
          double * const source
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < size)
    {
        for(int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&source[cmpt + owner[facei + beginFace]*nComps],
                        pbc[cmpt + facei*nComps]);
        }
    }
}

template <int nComps>
__global__
void cudaCoupledAddToSource
(
    const int beginFace,
    const int size,
    const int * const owner,
    const double * const pbc,
    const double * const pnf,
          double * const source
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < size)
    {
        for(int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&source[cmpt + owner[facei + beginFace]*nComps],
                        pnf[cmpt + facei*nComps]*pbc[cmpt + facei*nComps]);
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<class Type>
void Foam::deviceFvMatrix<Type>::setReference
(
    const label celli,
    const Type& value,
    const bool forceReference
)
{
    if ((forceReference || true /*psi_.needReference()*/) && celli >= 0)
    {

        deviceField<Type> dValue(1);
        dValue.copyIn(&value);

        const label nComps = pTraits<Type>::nComponents;

        // serial execution on the device
        cudaSetReference<nComps><<<1, 1>>>
        (
            celli,
            reinterpret_cast<const double*>(dValue.cdata()),
            reinterpret_cast<double *>(this->source().data()),
            this->diag().data()
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();

    }
}

template<class Type>
void Foam::deviceFvMatrix<Type>::addBoundaryDiag
(
    deviceField<scalar>& diag,
    const direction cmpt
) const
{
    label numPatches = psi_.mesh().boundaryMesh().size();
    for(label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label beginFace = psi_.mesh().boundaryMesh()[patchi].begin();
        const label size = psi_.mesh().boundaryMesh()[patchi].size();
        const deviceField<label>& owner = psi_.mesh().owner();
        tmp<deviceField<scalar>> internalCoeffsRef = this->internalCoeffs_[patchi].component(cmpt);
        const deviceField<scalar>& internalCoeffs = internalCoeffsRef.ref();
        bool sync = ((patchi + 1) == numPatches);

        label numBlocks = (size + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        if (numBlocks)
        {
            cudaAddBoundaryDiagToInternalField<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                beginFace,
                size,
                owner.cdata(),
                internalCoeffs.cdata(),
                diag.data()
            );
            CHECK_LAST_CUDA_ERROR();
        }
        if (sync)
            deviceSynchronize();

    }
    return;
}

template<class Type>
void Foam::deviceFvMatrix<Type>::addCmptAvBoundaryDiag
(
    deviceField<scalar>& diag
) const
{
    label numPatches = psi_.mesh().boundaryMesh().size();
    for(label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label beginFace = psi_.mesh().boundaryMesh()[patchi].begin();
        const label size = psi_.mesh().boundaryMesh()[patchi].size();
        const deviceField<label>& owner = psi_.mesh().owner();
        const deviceField<Type>& internalCoeffs = this->internalCoeffs_[patchi];
        bool sync = ((patchi + 1) == numPatches);

        const label nComps = pTraits<Type>::nComponents;
        label numBlocks = (size + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        if (numBlocks)
        {
            cudaAddCmptAvBoundaryDiagToInternalField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                beginFace,
                size,
                owner.cdata(),
                reinterpret_cast<const double*>(internalCoeffs.cdata()),
                diag.data()
            );
            CHECK_LAST_CUDA_ERROR();
        }
        if (sync)
            deviceSynchronize();

    }
}


template<class Type>
void Foam::deviceFvMatrix<Type>::addBoundarySource
(
    deviceField<Type>& source,
    const bool couples
) const
{
    label numPatches = psi_.mesh().boundaryMesh().size();
    for(label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label beginFace = psi_.mesh().boundaryMesh()[patchi].begin();
        const label size = psi_.mesh().boundaryMesh()[patchi].size();
        const deviceField<label>& owner = psi_.mesh().owner();
        const deviceField<Type>& pbc = this->boundaryCoeffs_[patchi];
        bool sync = ((patchi + 1) == numPatches);
        if (!psi_.boundaryField()[patchi].coupled())
        {

            const label nComps = pTraits<Type>::nComponents;
            int numBlocks = (size + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
            if (numBlocks)
            {
                cudaAddToSource<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    beginFace,
                    size,
                    owner.cdata(),
                    reinterpret_cast<const double*>(pbc.cdata()),
                    reinterpret_cast<double*>(source.data())
                );
                CHECK_LAST_CUDA_ERROR();
            }
            if (sync)
                deviceSynchronize();

        }
        else if (couples)
        {
            const devicePatchField<Type>& ptf = psi_.boundaryField()[patchi];
            const tmp<deviceField<Type>> tpnf = ptf.patchNeighbourField();
            const deviceField<Type>& pnf = tpnf();

            const label nComps = pTraits<Type>::nComponents;
            int numBlocks = (size + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
            if (numBlocks)
            {
                cudaCoupledAddToSource<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    beginFace,
                    size,
                    owner.cdata(),
                    reinterpret_cast<const double*>(pbc.cdata()),
                    reinterpret_cast<const double*>(pnf.cdata()),
                    reinterpret_cast<double*>(source.data())
                );
                CHECK_LAST_CUDA_ERROR();
            }
            if (sync)
                deviceSynchronize();

        }
    }

    return;
}
// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::deviceFvMatrix<Foam::scalar>::setReference
(
    const label celli,
    const scalar& value,
    const bool forceReference
);

#define makecudaFvMatrixExecutor(Type)                                     \
    template void Foam::deviceFvMatrix<Foam::Type>::addBoundaryDiag       \
    (                                                                     \
        deviceField<scalar>& diag,                                        \
        const direction cmpt                                              \
    ) const;                                                              \
    template void Foam::deviceFvMatrix<Foam::Type>::addCmptAvBoundaryDiag \
    (                                                                     \
        deviceField<scalar>& diag                                         \
    ) const;                                                              \
    template void Foam::deviceFvMatrix<Foam::Type>::addBoundarySource     \
    (                                                                     \
        deviceField<Type>& source,                                        \
        const bool couples                                                \
    ) const;

makecudaFvMatrixExecutor(scalar)
makecudaFvMatrixExecutor(vector)

// ************************************************************************* //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
