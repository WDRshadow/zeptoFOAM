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

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::setReference
(
    const label celli,
    const Type& value,
    const bool forceReference
)
{
    if ((forceReference || true /*psi_.needReference()*/) && celli >= 0)
    {
        this->source()[celli] += this->diag()[celli]*value;
        this->diag()[celli] += this->diag()[celli];
    }
}

template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::addBoundaryDiag
(
    deviceField<scalar>& diag,
    const direction cmpt
) const
{
    for(label patchi=0; patchi<psi_.mesh().boundaryMesh().size(); ++patchi)
    {
        const label beginFace = psi_.mesh().boundaryMesh()[patchi].begin();
        const label endFace = psi_.mesh().boundaryMesh()[patchi].end();
        const deviceField<label>& owner = psi_.mesh().owner();
        tmp<deviceField<scalar>> internalCoeffsRef = this->internalCoeffs_[patchi].component(cmpt);
        const deviceField<scalar>& internalCoeffs = internalCoeffsRef.ref();

        for(label facei=beginFace; facei<endFace; ++facei)
        {
            label own = owner[facei];
            label iLocFace = facei - beginFace;

            diag[own] += internalCoeffs[iLocFace];
        }
    }
}

template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::addCmptAvBoundaryDiag
(
    deviceField<scalar>& diag
) const
{
    for(label patchi=0; patchi<psi_.mesh().boundaryMesh().size(); ++patchi)
    {
        const label beginFace = psi_.mesh().boundaryMesh()[patchi].begin();
        const label endFace = psi_.mesh().boundaryMesh()[patchi].end();
        const deviceField<label>& owner = psi_.mesh().owner();
        const deviceField<Type>& internalCoeffs = this->internalCoeffs_[patchi];

        for(label facei=beginFace; facei<endFace; ++facei)
        {
            // Extract indices
            label own = owner[facei];
            label iLocFace = facei - beginFace;

            diag[own] += cmptAv(internalCoeffs[iLocFace]);
        }
    }
}

template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::addBoundarySource
(
    deviceField<Type>& source,
    const bool couples
) const
{
    const label nComps = pTraits<Type>::nComponents;
    double* sourcePtr = reinterpret_cast<double*>(source.data());
    for(int patchi=0; patchi<psi_.mesh().boundaryMesh().size(); ++patchi)
    {
        const int beginFace = psi_.mesh().boundaryMesh()[patchi].begin();
        const int endFace = psi_.mesh().boundaryMesh()[patchi].end();
        const int* owners = psi_.mesh().owner().cdata();
        const double* pbc = reinterpret_cast<const double*>(this->boundaryCoeffs_[patchi].cdata());
        if (!psi_.boundaryField()[patchi].coupled())
        {
            for(int facei=beginFace; facei<endFace; ++facei)
            {
                // Extract indices
                int own = owners[facei];
                int iLocFace = facei - beginFace;

                for(int cmpt=0; cmpt < nComps; ++cmpt)
                {
                    sourcePtr[cmpt + own*nComps] += pbc[cmpt + iLocFace*nComps];
                }
            }
        }
        else if (couples)
        {
            const devicePatchField<deviceField,Type>& ptf = psi_.boundaryField()[patchi];
            const tmp<deviceField<Type>> tpnf = ptf.patchNeighbourField();
            const double* pnf = reinterpret_cast<const double*>(tpnf().cdata());
            for(int facei=beginFace; facei<endFace; ++facei)
            {
                // Extract indices
                int own = owners[facei];
                int iLocFace = facei - beginFace;
                for(int cmpt=0; cmpt < nComps; ++cmpt)
                {
                    sourcePtr[cmpt + own*nComps] += pbc[cmpt + iLocFace*nComps]*pnf[cmpt + iLocFace*nComps];
                }
            }
        }
    }
    return;
}
// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::deviceFvMatrix<Foam::cpuField, Foam::scalar>::setReference
(
    const label celli,
    const scalar& value,
    const bool forceReference
);

template void Foam::deviceFvMatrix<Foam::cpuField, Foam::scalar>::addBoundaryDiag
(
    cpuField<scalar>& diag,
    const direction cmpt
) const;

template void Foam::deviceFvMatrix<Foam::cpuField, Foam::vector>::addBoundaryDiag
(
    cpuField<scalar>& diag,
    const direction cmpt
) const;

template void Foam::deviceFvMatrix<Foam::cpuField, Foam::scalar>::addCmptAvBoundaryDiag
(
    cpuField<scalar>& diag
) const;

template void Foam::deviceFvMatrix<Foam::cpuField, Foam::vector>::addCmptAvBoundaryDiag
(
    cpuField<scalar>& diag
) const;

template void Foam::deviceFvMatrix<Foam::cpuField, Foam::scalar>::addBoundarySource
(
    cpuField<scalar>& source,
    const bool couples
) const;

template void Foam::deviceFvMatrix<Foam::cpuField, Foam::vector>::addBoundarySource
(
    cpuField<vector>& source,
    const bool couples
) const;
// ************************************************************************* //
