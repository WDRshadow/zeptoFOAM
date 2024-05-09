/*---------------------------------------------------------------------------*  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     |
    \  /    A nd           | www.openfoam.com
     \/     M anipulation  |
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

#include "cudaDdtSchemeExecutor.H"
#include "kernels.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaFvcDdtPhiCoeff
(
    const int nFaces,
    const double small,
    const double * const phiPtr,
    const double * const phiCorrPtr,
    double * const ddtCouplingCoeff
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nFaces)
    {
        double magPhiCorr = 0.0;
        double magPhi = 0.0;
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            magPhi += phiPtr[nComps*facei+cmpt]*
                        phiPtr[nComps*facei+cmpt];
            magPhiCorr += phiCorrPtr[nComps*facei+cmpt]*
                            phiCorrPtr[nComps*facei+cmpt];
        }
        magPhi = std::sqrt(magPhi);
        magPhiCorr = sqrt(magPhiCorr);
        ddtCouplingCoeff[facei] -= min
        (
            magPhiCorr/(magPhi + small), 1.0
        );
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<class Type>
void cudaDdtSchemeExecutor::fvcDdtPhiCoeff
(
    const label nFaces,
    const deviceField<Type>& phi,
    const deviceField<Type>& phiCorr,
    deviceField<scalar>& ddtCouplingCoeff
) const
{
    if (nFaces)
    {
        const label nComps = pTraits<Type>::nComponents;
        int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaFvcDdtPhiCoeff<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            nFaces,
            SMALL,
            reinterpret_cast<const double*>(phi.cdata()),
            reinterpret_cast<const double*>(phiCorr.cdata()),
            ddtCouplingCoeff.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecudaDdtSchemeExecutor(Type)                       \
    template void cudaDdtSchemeExecutor::fvcDdtPhiCoeff<Type> \
    (                                                         \
        const label nFaces,                                   \
        const deviceField<Type>& phi,                         \
        const deviceField<Type>& phiCorr,                     \
        deviceField<scalar>& ddtCouplingCoeff                 \
    ) const;

makecudaDdtSchemeExecutor(scalar);
makecudaDdtSchemeExecutor(vector);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

