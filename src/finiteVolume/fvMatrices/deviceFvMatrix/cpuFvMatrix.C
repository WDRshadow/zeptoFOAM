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

        this->source()[celli] += this->diag()[celli]*value;
        this->diag()[celli] += this->diag()[celli];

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

        for(label facei = 0; facei < size; ++facei)
        {
            diag[owner[facei + beginFace]] += internalCoeffs[facei];
        }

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

        for(label facei = 0; facei < size; ++facei)
        {
            diag[owner[facei + beginFace]] += cmptAv(internalCoeffs[facei]);
        }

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

            for(label facei = 0; facei < size; ++facei)
            {
                source[owner[facei + beginFace]] += pbc[facei];
            }

        }
        else if (couples)
        {
            const devicePatchField<Type>& ptf = psi_.boundaryField()[patchi];
            const tmp<deviceField<Type>> tpnf = ptf.patchNeighbourField();
            const deviceField<Type>& pnf = tpnf();

            for(label facei = 0; facei < size; ++facei)
            {
                source[owner[facei + beginFace]] += cmptMultiply(pbc[facei], pnf[facei]);
            }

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

#define makecpuFvMatrixExecutor(Type)                                     \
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

makecpuFvMatrixExecutor(scalar)
makecpuFvMatrixExecutor(vector)

// ************************************************************************* //
