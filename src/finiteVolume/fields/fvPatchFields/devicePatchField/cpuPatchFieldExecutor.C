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

#include "cpuPatchFieldExecutor.H"
#include "devicePatchField.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template <typename T>
void Foam::cpuPatchFieldExecutor::computeGradientOnBoundaryFace
(
    const devicePatchField<T>& patchField,
    deviceField<T>& fld
) const
{
    for (label facei=0; facei < patchField.patch().size(); ++facei)
    {
        label globFacei = facei + patchField.patch().begin();
        fld.data()[facei] = patchField.mesh().deltaCoeffs().boundaryField()[patchField.patch().index()][facei]*
        (
            patchField.cdata()[facei] -
            patchField.internalField()[patchField.mesh().owner()[globFacei]]
        );
    }
    return;
}

template <typename T>
void Foam::cpuPatchFieldExecutor::computePatchInternalField
(
    const devicePatchField<T>& patchField,
    const deviceField<T>& internalField,
    deviceField<T>& pfld
) const
{
    const deviceField<label>& owner = patchField.mesh().owner();
    const label beginFace = patchField.patch().begin();
    for (label facei=0; facei<patchField.patch().size(); ++facei)
    {
        const label globFacei = facei + beginFace;
        pfld[facei] = internalField[owner[globFacei]];
    }

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeCpuPatchFieldExecutor(T)                                            \
    template void Foam::cpuPatchFieldExecutor::computeGradientOnBoundaryFace<T> \
    (                                                                           \
        const devicePatchField<T>& patchField,                                  \
        deviceField<T>& fld                                                     \
    ) const;                                                                    \
    template void Foam::cpuPatchFieldExecutor::computePatchInternalField<T>     \
    (                                                                           \
        const devicePatchField<T>& patchField,                                  \
        const deviceField<T>& internalField,                                    \
        deviceField<T>& pfld                                                    \
    ) const;

makeCpuPatchFieldExecutor(Foam::scalar)
makeCpuPatchFieldExecutor(Foam::vector)
makeCpuPatchFieldExecutor(Foam::tensor)

// ************************************************************************* //

