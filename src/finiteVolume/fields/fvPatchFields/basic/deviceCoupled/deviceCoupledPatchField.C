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

#include "deviceCoupledPatchField.H"
#include "deviceSurfaceField.H"
#include "deviceMesh.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <template<class> class deviceField, typename T>
Foam::deviceCoupledPatchField<deviceField, T>::deviceCoupledPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh<deviceField>& mesh,
    const word&           type,
    const T* srcData
):
    Foam::devicePatchField<deviceField, T>::devicePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    ),
    Foam::deviceLduInterfaceField<deviceField,T>::deviceLduInterfaceField()
{
}

// Initialize a field boundary patch. This constructor assumes that
// the boundary condition does not need internal states.
template <template<class> class deviceField, typename T>
Foam::deviceCoupledPatchField<deviceField, T>::deviceCoupledPatchField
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
    ),
    Foam::deviceLduInterfaceField<deviceField,T>::deviceLduInterfaceField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>> Foam::deviceCoupledPatchField<deviceField,T>::gradientInternalCoeffs
(
    const deviceField<Foam::scalar>& deltaCoeffs
) const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(this->size(), -T(pTraits<T>::one))
    );
    for (label cmpt = 0; cmpt < pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= deltaCoeffs;
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
    //return -T(pTraits<T>::one)*deltaCoeffs;
}


template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>> Foam::deviceCoupledPatchField<deviceField,T>::gradientInternalCoeffs() const
{
    NotImplemented;
    return *this;
//    return -T(pTraits<T>::one)*this->patch().deltaCoeffs();
}


template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>> Foam::deviceCoupledPatchField<deviceField,T>::gradientBoundaryCoeffs
(
    const deviceField<Foam::scalar>& deltaCoeffs
) const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(this->size(), T(pTraits<T>::one))
    );
    for (label cmpt = 0; cmpt < pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= deltaCoeffs;
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
    //return T(pTraits<T>::one)*deltaCoeffs;
}


template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>> Foam::deviceCoupledPatchField<deviceField, T>::gradientBoundaryCoeffs() const
{
    NotImplemented;
    return *this;
//    return -this->gradientInternalCoeffs();
}

template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>>
Foam::deviceCoupledPatchField<deviceField,T>::valueInternalCoeffs
(
    const tmp<deviceField<scalar>>& w
) const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(this->size(), T(pTraits<T>::one))
    );
    for (label cmpt = 0; cmpt <pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= w.cref();
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
    //return T(pTraits<T>::one)*w;
}


template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>>
Foam::deviceCoupledPatchField<deviceField,T>::valueBoundaryCoeffs
(
    const tmp<deviceField<scalar>>& w
) const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(this->size(), T(pTraits<T>::one))
    );
    for (label cmpt = 0; cmpt <pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= (temp_1.ref() - w.cref());
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
    //return T(pTraits<T>::one)*(1.0 - w);
}
// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#ifdef have_cuda
template class Foam::deviceCoupledPatchField<Foam::cudaField, Foam::scalar>;
template class Foam::deviceCoupledPatchField<Foam::cudaField, Foam::vector>;
template class Foam::deviceCoupledPatchField<Foam::cudaField, Foam::tensor>;
#else
template class Foam::deviceCoupledPatchField<Foam::cpuField, Foam::scalar>;
template class Foam::deviceCoupledPatchField<Foam::cpuField, Foam::vector>;
template class Foam::deviceCoupledPatchField<Foam::cpuField, Foam::tensor>;
#endif

// ************************************************************************* //
