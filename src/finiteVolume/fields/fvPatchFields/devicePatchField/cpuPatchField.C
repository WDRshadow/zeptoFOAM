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

#include "deviceField.H"
#include "devicePatchField.C"
#include "deviceMesh.H"
#include "deviceSurfaceField.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //
template <typename T>
const Foam::deviceField<Foam::vector>& Foam::devicePatchField<T>::delta() const
{
    NotImplemented;
    deviceField<vector> a;
	return a;
}

template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::devicePatchField<T>::snGrad() const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>
        {
            this->patch().size()
        }
    );
    for (label facei=0; facei < this->patch().size(); ++facei)
    {
        label globFacei = facei + this->patch().begin();
        tfld.ref().data()[facei] = this->mesh().deltaCoeffs().boundaryField()[this->patch().index()][facei]*
        (
            this->cdata()[facei] -
            this->internalField_[this->mesh().owner()[globFacei]]
        );
    }
    return tfld;
}

template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::devicePatchField<T>::patchInternalField() const
{
    tmp<deviceField<T>> tpfld
    (
        new deviceField<T>
        (
            this->patch().size()
        )
    );

    deviceField<T>& pfld = tpfld.ref();
    const deviceField<label>& owner = this->mesh().owner();
    const label beginFace = this->patch().begin();
    for (label facei=0; facei<this->patch().size(); ++facei)
    {
        const label globFacei = facei + beginFace;
        pfld[facei] = this->internalField_[owner[globFacei]];
    }

    return tpfld;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::devicePatchField<Foam::scalar>;
template class Foam::devicePatchField<Foam::vector>;
template class Foam::devicePatchField<Foam::tensor>;

// ************************************************************************* //
