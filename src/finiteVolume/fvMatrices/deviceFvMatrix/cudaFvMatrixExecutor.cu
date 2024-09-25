/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "cudaFvMatrixExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaCoupledPatchRelax
(
    const int beginFace,
    const int nPatchFaces,
    const int* owner,
    const double * const iCoeffs,
    const double * const pCoeffs,
          double * const D,
          double * const sumOff
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nPatchFaces; facei+=stride)
    {
        const int own = owner[beginFace + facei];
        atomicAdd(&D[own], iCoeffs[nComps*facei + 0]);
        atomicAdd(&sumOff[own], fabs(pCoeffs[nComps*facei + 0]));
    }
}

template<int nComps>
__global__
void cudaNonCoupledPatchRelax
(
    const int beginFace,
    const int nPatchFaces,
    const int* owner,
    const double * const iCoeffs,
          double * const D
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nPatchFaces; facei+=stride)
    {
        double maxCmptMag = 0.;
        double cmptMag;
        for(int iComp=0; iComp<nComps; ++iComp)
        {
            cmptMag = fabs(iCoeffs[nComps*facei + iComp]);
            if(cmptMag > maxCmptMag)
            {
                maxCmptMag = cmptMag;
            }
        }

        atomicAdd(&D[owner[beginFace + facei]], maxCmptMag);
    }
}

__global__
void cudaDiagRelax
(
    const int nCells,
    const double * const sumOff,
          double * const D
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli=idx; celli<nCells; celli+=stride)
    {
        D[celli] = max(fabs(D[celli]), sumOff[celli]);
    }
}

template<int nComps>
__global__
void cudaCoupledPatchUnrelax
(
    const int beginFace,
    const int nPatchFaces,
    const int* owner,
    const double * const iCoeffs,
          double * const D
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nPatchFaces; facei+=stride)
    {
        atomicAdd(&D[owner[beginFace + facei]], -iCoeffs[nComps*facei + 0]);
    }
}

template<int nComps>
__global__
void cudaNonCoupledPatchUnrelax
(
    const int beginFace,
    const int nPatchFaces,
    const int* owner,
    const double * const iCoeffs,
          double * const D
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nPatchFaces; facei+=stride)
    {
        double cmptVal;
        double cmptMin = 1.7976931348623158e+308;
        for(int iComp=0; iComp<nComps; ++iComp)
        {
            cmptVal = iCoeffs[nComps*facei + iComp];
            if(cmptVal < cmptMin)
            {
                cmptMin = cmptVal;
            }
        }

        atomicAdd(&D[owner[beginFace + facei]], -cmptMin);
    }
}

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < size; facei += stride)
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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < size; facei += stride)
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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < size; facei += stride)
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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < size; facei += stride)
    {
        for(int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&source[cmpt + owner[facei + beginFace]*nComps],
                        pnf[cmpt + facei*nComps]*pbc[cmpt + facei*nComps]);
        }
    }
}

__global__
void cudaAddToInternalField
(
    const int beginFace,
    const int size,
    const int * const owner,
    const double * const pf,
    double * const intf
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < size; facei += stride)
    {
        atomicAdd(&intf[owner[facei + beginFace]], pf[facei]);
    }
}

__global__
void cudaSetSource
(
    const int size,
    const int nIntFaces,
    const int * const cellLabels,
    const int * const cellFaces,
    const int * const cellFacesStart,
    const int * const own,
    const int * const nei,
    const double * const values,
    double * upper,
    double * lower,
    double * source
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;    
    for(int i = idx; i < size; i += stride)
    {
        const int celli = cellLabels[i];
        const double& value = values[i];

        for(int j=cellFacesStart[celli]; j<cellFacesStart[celli+1]; ++j)
        {
            const int facei = cellFaces[j];
            if (facei < nIntFaces)
            {
                if (!lower)
                {
                    if (celli == own[facei])
                    {
                        atomicAdd(&source[nei[facei]], -upper[facei]*value);
                    }
                    else
                    {
                        atomicAdd(&source[own[facei]], -upper[facei]*value);
                    }

                    upper[facei] = 0.0;
                }
                else
                {
                    if (celli == own[facei])
                    {
                        atomicAdd(&source[nei[facei]], -lower[facei]*value);
                    }
                    else
                    {
                        atomicAdd(&source[own[facei]], -upper[facei]*value);
                    }

                    upper[facei] = 0.0;
                    lower[facei] = 0.0;
                }
            }
        }
    }
    return;
}

__global__
void cudaSetSourceFromPatch
(
    // const int faceColoringSize,
    // const int nCells,
    const int size,
    const int nIntFaces,
    const int * const cellLabels,
    const int * const cellFaces,
    const int * const cellFacesStart,
    const int * const faceColoring,
    const int * const own,
    const int * const nei,
    const double * const values,
    double * upper,
    double * lower,
    double * source
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int i = idx; i < size; i += stride)
    {
        const int celli = cellLabels[i];
        const double& value = values[i];

        // for(int j=cellFacesStart[celli]; j<cellFacesStart[celli+1]; ++j)
        for(int j=cellFacesStart[i]; j<cellFacesStart[i+1]; ++j)
        {
            const int facei = cellFaces[j];
            // if(facei < 0) printf("_!_ facei < 0\n");
            // if(facei < nIntFaces && faceColoring[j] == i && (nei[facei] >= nCells || own[facei] >= nCells))
            // {
            //     printf("_!_ index out of bound _!_\n");
            // }

            if (facei < nIntFaces && faceColoring[j] == i) // celli)
                // && (nei[facei] < nCells && own[facei] < nCells))
            {                
                // if(j >= faceColoringSize)
                // {
                //     printf("_!_ j out of bound\n");
                // }
                
                // if(nei[facei] >= nCells || own[facei] >= nCells)
                // {
                //     printf("_!_ index out of bound _!_\n");
                // }
                
                if (!lower)
                {
                    if (celli == own[facei])
                    {
                        atomicAdd(&source[nei[facei]], -upper[facei]*value);
                    }
                    else
                    {
                        atomicAdd(&source[own[facei]], -upper[facei]*value);
                    }

                    upper[facei] = 0.0; // += 10000000.0;
                }
                else
                {
                    if (celli == own[facei])
                    {
                        atomicAdd(&source[nei[facei]], -lower[facei]*value);
                    }
                    else
                    {
                        atomicAdd(&source[own[facei]], -upper[facei]*value);
                    }

                    upper[facei] = 0.0; // += 1000000.0;
                    lower[facei] = 0.0; // += 1000000.0;
                }
            }
        }
    }
    return;
}


__global__
void cudaCheckUpper
(
    const int size,
    const double * const upper,
    int * counter
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int i = idx; i < size; i += stride)
    {
        if(upper[i] > 1500000.0)
        {
            counter[0] += 1;
        }
    }
}


__global__
void cudaSetCoeffs
(
    const int size,
    const int patchi,
    const int nIntFaces,
    const int * const cellLabels,
    const int * const cellFaces,
    const int * const cellFacesStart,
    const int * const extFacesToPatch,
    const int * const locToGlobFaceIdx,
    double * internalCoeffsPatchi,
    double * boundaryCoeffsPatchi
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int i = idx; i < size; i += stride)
    {
        const int celli = cellLabels[i];
        
        // for(int j=cellFacesStart[celli]; j<cellFacesStart[celli+1]; ++j)
        for(int j=cellFacesStart[i]; j<cellFacesStart[i+1]; ++j)
        {
            const int facei = cellFaces[j];
            const int extFacei = facei - nIntFaces;

            if (facei >= nIntFaces && extFacesToPatch[extFacei] == patchi)
            {
                const int patchFacei = locToGlobFaceIdx[extFacei];

                internalCoeffsPatchi[patchFacei] = 0.0;
                boundaryCoeffsPatchi[patchFacei] = 0.0;
            }
        }
    }
    return;
}

__global__
void cudaSetVectors
(
    const int size,
    const int * const cellLabels,
    const double * const values,
    const double * const diag,
    double * psi,
    double * source
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int i = idx; i < size; i += stride)
    {
        const int celli = cellLabels[i];
        const double& value = values[i];

        psi[celli] = value;
        source[celli] = value*diag[celli];
    }
    return;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<class Type>
void Foam::cudaFvMatrixExecutor::coupledPatchRelax
(
    const label beginFace,
    const deviceField<label>& owner,
    const deviceField<Type>& iCoeffs,
    const deviceField<Type>& pCoeffs,
    deviceField<scalar>& D,
    deviceField<scalar>& sumOff
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(iCoeffs.size());
    if (numBlocks)
    {
        cudaCoupledPatchRelax<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            iCoeffs.size(),
            owner.cdata(),
            reinterpret_cast<const double*>(iCoeffs.cdata()),
            reinterpret_cast<const double*>(pCoeffs.cdata()),
            D.data(),
            sumOff.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
}

template<class Type>
void Foam::cudaFvMatrixExecutor::nonCoupledPatchRelax
(
    const label beginFace,
    const deviceField<label>& owner,
    const deviceField<Type>& iCoeffs,
    deviceField<scalar>& D
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(iCoeffs.size());
    if (numBlocks)
    {
        cudaNonCoupledPatchRelax<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            iCoeffs.size(),
            owner.cdata(),
            reinterpret_cast<const double*>(iCoeffs.cdata()),
            D.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
}

void Foam::cudaFvMatrixExecutor::diagRelax
(
    const deviceField<scalar>& sumOff,
    deviceField<scalar>& D
) const
{
    const int numBlocks = SET_NUM_BLOCKS(D.size());
    if (numBlocks)
    {
        cudaDiagRelax<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            D.size(),
            sumOff.cdata(),
            D.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
}

template<class Type>
void Foam::cudaFvMatrixExecutor::coupledPatchUnrelax
(
    const label beginFace,
    const deviceField<label>& owner,
    const deviceField<Type>& iCoeffs,
    deviceField<scalar>& D
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(iCoeffs.size());
    if (numBlocks)
    {
        cudaCoupledPatchUnrelax<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            iCoeffs.size(),
            owner.cdata(),
            reinterpret_cast<const double*>(iCoeffs.cdata()),
            D.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
}

template<class Type>
void Foam::cudaFvMatrixExecutor::nonCoupledPatchUnrelax
(
    const label beginFace,
    const deviceField<label>& owner,
    const deviceField<Type>& iCoeffs,
    deviceField<scalar>& D
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(iCoeffs.size());
    if (numBlocks)
    {
        cudaNonCoupledPatchUnrelax<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            iCoeffs.size(),
            owner.cdata(),
            reinterpret_cast<const double*>(iCoeffs.cdata()),
            D.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
}

template<class Type>
void cudaFvMatrixExecutor::setReference
(
    const label celli,
    const Type& value,
    deviceField<Type>& source,
    deviceField<scalar>& diag
) const
{
    deviceField<Type> dValue(1);
    dValue.copyIn(&value);
    const label nComps = pTraits<Type>::nComponents;

    // serial execution on the device
    cudaSetReference<nComps><<<1, 1>>> // CUDA_SERIAL
    (
        celli,
        reinterpret_cast<const double*>(dValue.cdata()),
        reinterpret_cast<double *>(source.data()),
        diag.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaFvMatrixExecutor::addBoundaryDiagToInternalField
(
    const label beginFace,
    const label size,
    const deviceField<label>& owner,
    const deviceField<scalar>& internalCoeffs,
    deviceField<scalar>& diag
) const
{
    const int numBlocks = SET_NUM_BLOCKS(size);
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
    return;
}

template<class Type>
void cudaFvMatrixExecutor::addCmptAvBoundaryDiagToInternalField
(
    const label beginFace,
    const label size,
    const deviceField<label>& owner,
    const deviceField<Type>& internalCoeffs,
    deviceField<scalar>& diag
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(size);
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
    return;
}

template<class Type>
void cudaFvMatrixExecutor::addToSource
(
    const label beginFace,
    const label size,
    const deviceField<label>& owner,
    const deviceField<Type>& pbc,
    deviceField<Type>& source
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(size);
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
    return;
}

template<class Type>
void cudaFvMatrixExecutor::coupledAddToSource
(
    const label beginFace,
    const label size,
    const deviceField<label>& owner,
    const deviceField<Type>& pbc,
    const deviceField<Type>& pnf,
    deviceField<Type>& source
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(size);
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
    return;
}

void cudaFvMatrixExecutor::addToInternalField
(
    const label beginFace,
    const label size,
    const deviceField<label>& owner,
    const deviceField<scalar>& pf,
    deviceField<scalar>& intf
) const
{
    const int numBlocks = SET_NUM_BLOCKS(size);
    if (numBlocks)
    {
        cudaAddToInternalField<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            size,
            owner.cdata(),
            pf.cdata(),
            intf.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

/*template<class Type>
void cudaFvMatrixExecutor::setMatrix
(
    const deviceMesh& mesh,
    const deviceField<label>& cellLabels,
    const deviceField<Type>& values,
    deviceField<scalar>& upper,
    deviceField<scalar>& lower,
    deviceField<Type>& source,
    FieldField<deviceField, Type>& internalCoeffs,
    FieldField<deviceField, Type>& boundaryCoeffs
) const
{
    const label size = cellLabels.size();

    const deviceField<label>& cells = mesh.cellFaces();

    const int numBlocks = SET_NUM_BLOCKS(size);
    cudaSetSource<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        mesh.nInternalFaces(),
        cellLabels.cdata(),
        mesh.cellFaces().cdata(),
        mesh.cellFacesStart().cdata(),
        mesh.owner().cdata(),
        mesh.neighbour().cdata(),
        reinterpret_cast<const double*>(values.cdata()),
        upper.data(),
        lower.data(), //(!lower.data()) ? lower.data() : upper.data(), //symmetric
        reinterpret_cast<double*>(source.data())
    );

    for(label patchi=0; patchi < mesh.boundaryMesh().size(); ++patchi)
    {
        if(internalCoeffs[patchi].size())
        {
            cudaSetCoeffs<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                size,
                patchi,
                mesh.nInternalFaces(),
                cellLabels.cdata(),
                mesh.cellFaces().cdata(),
                mesh.cellFacesStart().cdata(),
                mesh.extFacesToPatch().cdata(),
                mesh.locToGlobFaceIdx().cdata(),
                reinterpret_cast<double*>(internalCoeffs[patchi].data()),
                reinterpret_cast<double*>(boundaryCoeffs[patchi].data())
            );
        }
    }
    
    CHECK_LAST_CUDA_ERROR();

    return;
}*/

template<class Type>
void cudaFvMatrixExecutor::setMatrixFromPatch
(
    const deviceMesh& mesh,
    const devicePatchField<Type>& patchField,
    deviceField<scalar>& upper,
    deviceField<scalar>& lower,
    deviceField<Type>& source,
    FieldField<deviceField, Type>& internalCoeffs,
    FieldField<deviceField, Type>& boundaryCoeffs
) const
{
    const label size = patchField.faceCells().size();

    const int numBlocks = SET_NUM_BLOCKS(size);
    cudaSetSourceFromPatch<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    // cudaSetSourceFromPatch<<<1, 1>>>
    (
        // patchField.faceColoring().size(),
        // mesh.nCells(),
        size,
        mesh.nInternalFaces(),
        patchField.faceCells().cdata(),
        patchField.cellFaces().cdata(),
        patchField.cellFacesStart().cdata(),
        patchField.faceColoring().cdata(),
        mesh.owner().cdata(),
        mesh.neighbour().cdata(),
        reinterpret_cast<const double*>(patchField.patchInternalField()().cdata()),
        upper.data(),
        lower.data(), //(!lower.data()) ? lower.data() : upper.data(), //symmetric
        reinterpret_cast<double*>(source.data())
    );

    // deviceField<label> counter(1, Zero);
    // cudaCheckUpper<<<1, 1>>>
    // (
    //     upper.size(),
    //     upper.cdata(),
    //     counter.data()
    // );
    // labelList cpuCounter(1);
    // counter.copyOut(cpuCounter);
    // if(cpuCounter[0]!=0) Info << "--- counter = " << cpuCounter[0] << nl;
    // cpuCounter[0] = Zero;

    for(label patchi=0; patchi < mesh.boundaryMesh().size(); ++patchi)
    {
        if(internalCoeffs[patchi].size())
        {
            cudaSetCoeffs<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                size,
                patchi,
                mesh.nInternalFaces(),
                patchField.faceCells().cdata(),
                patchField.cellFaces().cdata(),
                patchField.cellFacesStart().cdata(),
                mesh.extFacesToPatch().cdata(),
                mesh.locToGlobFaceIdx().cdata(),
                reinterpret_cast<double*>(internalCoeffs[patchi].data()),
                reinterpret_cast<double*>(boundaryCoeffs[patchi].data())
            );
        }
    }
    
    CHECK_LAST_CUDA_ERROR();

    return;
}

template<class Type>
void cudaFvMatrixExecutor::setVectors
(
    const deviceField<label>& cellLabels,
    const deviceField<Type>& values,
    const deviceField<scalar>& diag, 
    deviceField<Type>& psi,
    deviceField<Type>& source
) const
{
    const label size = cellLabels.size();
    const int numBlocks = SET_NUM_BLOCKS(size);
    cudaSetVectors<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        cellLabels.cdata(),
        reinterpret_cast<const double*>(values.cdata()),
        diag.cdata(),
        reinterpret_cast<double*>(psi.data()),
        reinterpret_cast<double*>(source.data())
    );

    CHECK_LAST_CUDA_ERROR();

    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecudaFvMatrixExecutor(Type)                                          \
    template                                                                    \
    void cudaFvMatrixExecutor::coupledPatchRelax<Foam::Type>                    \
    (                                                                           \
        const label beginFace,                                                  \
        const deviceField<label>& owner,                                        \
        const deviceField<Type>& iCoeffs,                                       \
        const deviceField<Type>& pCoeffs,                                       \
        deviceField<scalar>& D,                                                 \
        deviceField<scalar>& sumOff                                             \
    ) const;                                                                    \
    template                                                                    \
    void cudaFvMatrixExecutor::nonCoupledPatchRelax<Foam::Type>                 \
    (                                                                           \
        const label beginFace,                                                  \
        const deviceField<label>& owner,                                        \
        const deviceField<Type>& iCoeffs,                                       \
        deviceField<scalar>& D                                                  \
    ) const;                                                                    \
    template                                                                    \
    void cudaFvMatrixExecutor::coupledPatchUnrelax<Foam::Type>                  \
    (                                                                           \
        const label beginFace,                                                  \
        const deviceField<label>& owner,                                        \
        const deviceField<Type>& iCoeffs,                                       \
        deviceField<scalar>& D                                                  \
    ) const;                                                                    \
    template                                                                    \
    void cudaFvMatrixExecutor::nonCoupledPatchUnrelax<Foam::Type>               \
    (                                                                           \
        const label beginFace,                                                  \
        const deviceField<label>& owner,                                        \
        const deviceField<Type>& iCoeffs,                                       \
        deviceField<scalar>& D                                                  \
    ) const;                                                                    \
    template                                                                    \
    void cudaFvMatrixExecutor::setReference<Foam::Type>                         \
    (                                                                           \
        const label celli,                                                      \
        const Type& value,                                                      \
        deviceField<Type>& source,                                              \
        deviceField<scalar>& diag                                               \
    ) const;                                                                    \
    template                                                                    \
    void cudaFvMatrixExecutor::addCmptAvBoundaryDiagToInternalField<Foam::Type> \
    (                                                                           \
        const label beginFace,                                                  \
        const label size,                                                       \
        const deviceField<label>& owner,                                        \
        const deviceField<Type>& internalCoeffs,                                \
        deviceField<scalar>& diag                                               \
    ) const;                                                                    \
    template                                                                    \
    void cudaFvMatrixExecutor::addToSource<Foam::Type>                          \
    (                                                                           \
        const label beginFace,                                                  \
        const label size,                                                       \
        const deviceField<label>& owner,                                        \
        const deviceField<Type>& pbc,                                           \
        deviceField<Type>& source                                               \
    ) const;                                                                    \
    template                                                                    \
    void cudaFvMatrixExecutor::coupledAddToSource<Foam::Type>                   \
    (                                                                           \
        const label beginFace,                                                  \
        const label size,                                                       \
        const deviceField<label>& owner,                                        \
        const deviceField<Type>& pbc,                                           \
        const deviceField<Type>& pnf,                                           \
        deviceField<Type>& source                                               \
    ) const;                                                                    \
    template                                                                    \
    void cudaFvMatrixExecutor::setMatrixFromPatch<Foam::Type>                            \
    (                                                                           \
        const deviceMesh& mesh, \
        const devicePatchField<Type>& patchField,  \
        deviceField<scalar>& upper, \
        deviceField<scalar>& lower, \
        deviceField<Type>& source, \
        FieldField<deviceField, Type>& internalCoeffs, \
        FieldField<deviceField, Type>& boundaryCoeffs \
    ) const;                                                                    \
    template                                                                    \
    void cudaFvMatrixExecutor::setVectors<Foam::Type>                           \
    (                                                                           \
        const deviceField<label>& cellLabels,                                   \
        const deviceField<Type>& values,                                        \
        const deviceField<scalar>& diag,                                        \
        deviceField<Type>& psi,                                                 \
        deviceField<Type>& source                                               \
    ) const;

makecudaFvMatrixExecutor(scalar)
makecudaFvMatrixExecutor(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

