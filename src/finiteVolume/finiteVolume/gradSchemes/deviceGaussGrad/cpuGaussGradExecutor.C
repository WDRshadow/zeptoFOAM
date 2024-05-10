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

#include "cpuGaussGradExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<class Type>
void cpuGaussGradExecutor::computeGaussGradInternal
(
    const label nFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<vector>& Sf,
    const deviceField<Type>& issf,
    deviceField<typename outerProduct<vector, Type>::type>& igGrad
) const
{
    for(label facei = 0; facei < nFaces; ++facei)
    {
        const typename outerProduct<vector, Type>::type Sfssf = Sf[facei]*issf[facei];;
        igGrad[owner[facei]] += Sfssf;
        igGrad[neighbour[facei]] -= Sfssf;
    }
    return;
}

template<class Type>
void cpuGaussGradExecutor::computeGaussGradBoundary
(
    const label beginFace,
    const label patchSize,
    const deviceField<label>& owner,
    const deviceField<vector>& pSf,
    const deviceField<Type>& pssf,
    deviceField<typename outerProduct<vector, Type>::type>& igGrad
) const
{
    for(label facei = 0; facei < patchSize; ++facei)
    {
        igGrad[owner[facei + beginFace]] += pSf[facei]*pssf[facei];
    }
    return;
}

template<class Type>
void cpuGaussGradExecutor::correctGaussGradBoundary
(
    const label patchSize,
    const deviceField<vector>& Sf,
    const deviceField<scalar>& magSf,
    const deviceField<Type>& snGrad,
    deviceField<typename outerProduct<vector, Type>::type>& pgGradbf
) const
{
    for (label facei = 0; facei < patchSize; ++facei)
    {
        const vector n = Sf[facei] / magSf[facei];
        pgGradbf[facei] += n *
        (
            snGrad[facei] - (n & pgGradbf[facei])
        );
    }
    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecpuGaussGradExecutor(Type)                                   \
    template void cpuGaussGradExecutor::computeGaussGradInternal<Type>   \
    (                                                                    \
        const label nFaces,                                              \
        const deviceField<label>& owner,                                 \
        const deviceField<label>& neighbour,                             \
        const deviceField<vector>& Sf,                                   \
        const deviceField<Type>& issf,                                   \
        deviceField<typename outerProduct<vector, Type>::type>& igGrad   \
    ) const;                                                             \
    template void cpuGaussGradExecutor::computeGaussGradBoundary<Type>   \
    (                                                                    \
        const label beginFace,                                           \
        const label endFace,                                             \
        const deviceField<label>& owner,                                 \
        const deviceField<vector>& pSf,                                  \
        const deviceField<Type>& pssf,                                   \
        deviceField<typename outerProduct<vector, Type>::type>& igGrad   \
    ) const;                                                             \
    template void cpuGaussGradExecutor::correctGaussGradBoundary<Type>   \
    (                                                                    \
        const label patchSize,                                           \
        const deviceField<vector>& Sf,                                   \
        const deviceField<scalar>& magSf,                                \
        const deviceField<Type>& snGrad,                                 \
        deviceField<typename outerProduct<vector, Type>::type>& pgGradbf \
    ) const;

makecpuGaussGradExecutor(scalar)
makecpuGaussGradExecutor(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

