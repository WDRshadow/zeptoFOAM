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

#include "deviceFixedValuePatchField.H"
#include "deviceMesh.H"
#include "deviceSurfaceField.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <template<class> class deviceField, typename T>
Foam::deviceFixedValuePatchField<deviceField, T>::deviceFixedValuePatchField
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

// Initialize a field boundary patch. This constructor assumes
// that the boundary condition does not need internal states.
template <template<class> class deviceField, typename T>
Foam::deviceFixedValuePatchField<deviceField, T>::deviceFixedValuePatchField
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
Foam::deviceFixedValuePatchField<deviceField, T>::~deviceFixedValuePatchField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Return the matrix diagonal coefficients corresponding to the
//  evaluation of the value of this patchField with given weights
template <template<class> class deviceField, typename T>    
Foam::tmp<deviceField<T>> Foam::deviceFixedValuePatchField<deviceField, T>::valueInternalCoeffs
(
    const tmp<deviceField<scalar>>& 
) const
{
    return tmp<deviceField<T>>
    (
        new deviceField<T>(this->size(), Zero)
    );
}

//- Return the matrix source coefficients corresponding to the
//  evaluation of the value of this patchField with given weights
template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>> Foam::deviceFixedValuePatchField<deviceField, T>::valueBoundaryCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    return *this;
}

//- Return the matrix diagonal coefficients corresponding to the
//  evaluation of the gradient of this patchField
template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>> Foam::deviceFixedValuePatchField<deviceField, T>::gradientInternalCoeffs() const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(this->size(), -pTraits<T>::one)
    );
    for (label cmpt = 0; cmpt < pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= this->mesh().deltaCoeffs().boundaryField()[this->patch().index()];
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
};

//- Return the matrix diagonal coefficients corresponding to the
//  evaluation of the gradient of this patchField
template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>> Foam::deviceFixedValuePatchField<deviceField, T>::gradientBoundaryCoeffs() const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(*this)
    );
    // tfld.ref() *= *this;
    for (label cmpt = 0; cmpt < pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= this->mesh().deltaCoeffs().boundaryField()[this->patch().index()];
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
};

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#ifdef have_cuda
template class Foam::deviceFixedValuePatchField<Foam::cudaField, Foam::scalar>;
template class Foam::deviceFixedValuePatchField<Foam::cudaField, Foam::vector>;
template class Foam::deviceFixedValuePatchField<Foam::cudaField, Foam::tensor>;
#else
template class Foam::deviceFixedValuePatchField<Foam::cpuField, Foam::scalar>;
template class Foam::deviceFixedValuePatchField<Foam::cpuField, Foam::vector>;
template class Foam::deviceFixedValuePatchField<Foam::cpuField, Foam::tensor>;
#endif

// ************************************************************************* //
