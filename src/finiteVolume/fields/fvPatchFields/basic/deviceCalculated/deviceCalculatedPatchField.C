/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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

#include "deviceCalculatedPatchField.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly
// passing all the needed data.
template <template<class> class deviceField, typename T>
Foam::deviceCalculatedPatchField<deviceField, T>::deviceCalculatedPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh<deviceField>& mesh,
    const word&           type,
          T*              srcData
):
    Foam::devicePatchField<deviceField, T>::devicePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    )
{
}

// Initialize a field boundary patch. This constructor assumes that
// the boundary condition does not need internal states.
template <template<class> class deviceField, typename T>
Foam::deviceCalculatedPatchField<deviceField, T>::deviceCalculatedPatchField
(
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh<deviceField>& mesh,
        const word&           type,
              T               value
):
    Foam::devicePatchField<deviceField, T>::devicePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    )
{
}

// Default destructor for the class
template <template<class> class deviceField, typename T>
Foam::deviceCalculatedPatchField<deviceField, T>::~deviceCalculatedPatchField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Return the matrix diagonal coefficients corresponding to the
//  evaluation of the value of this patchField with given weights
template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>> Foam::deviceCalculatedPatchField<deviceField, T>::valueInternalCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    FatalErrorInFunction
        << "cannot be called for a deviceCalculatedPatchField"
        << "\n    on patch " << this->patch().name()
        // << " of field " << this->internalField().name()
        << "\n    You are probably trying to solve for a field with a "
           "default boundary condition."
        << abort(FatalError);

    return *this;
}

//- Return the matrix source coefficients corresponding to the
//  evaluation of the value of this patchField with given weights
template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>> Foam::deviceCalculatedPatchField<deviceField, T>::valueBoundaryCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{   
    FatalErrorInFunction
        << "cannot be called for a deviceCalculatedPatchField"
        << "\n    on patch " << this->patch().name()
        // << " of field " << this->internalField().name()
        << "\n    You are probably trying to solve for a field with a "
           "default boundary condition."
        << abort(FatalError);

    return *this;
}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#ifdef have_cuda
template class Foam::deviceCalculatedPatchField<Foam::cudaField, Foam::scalar>;
template class Foam::deviceCalculatedPatchField<Foam::cudaField, Foam::vector>;
template class Foam::deviceCalculatedPatchField<Foam::cudaField, Foam::tensor>;
#else
template class Foam::deviceCalculatedPatchField<Foam::cpuField, Foam::scalar>;
template class Foam::deviceCalculatedPatchField<Foam::cpuField, Foam::vector>;
template class Foam::deviceCalculatedPatchField<Foam::cpuField, Foam::tensor>;
#endif

// ************************************************************************* //
