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

#include "deviceZeroGradientPatchField.H"
#include "kernels.H"
#ifdef have_cuda
#include "cudaField.H"
#include "cudaSurfaceInterpolationSchemes.cuh"
#else
#include "cpuField.H"
#include "cpuSurfaceInterpolationSchemes.H"
#endif
#include "deviceMesh.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <template<class> class deviceField, typename T>
Foam::deviceZeroGradientPatchField<deviceField, T>::deviceZeroGradientPatchField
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
Foam::deviceZeroGradientPatchField<deviceField, T>::deviceZeroGradientPatchField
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
Foam::deviceZeroGradientPatchField<deviceField, T>::~deviceZeroGradientPatchField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Evaluate the patch field, sets updated() to false
template <template<class> class deviceField, typename T>
void Foam::deviceZeroGradientPatchField<deviceField, T>::evaluate
(
    // const Pstream::commsTypes commsType =
    //     Pstream::commsTypes::blocking
)
{
    if (!this->updated())
    {
        this->updateCoeffs();
    }

    kernels::copyInternalToBoundary<pTraits<T>::nComponents>
    (
        this->patch().begin(),
        this->patch().end(),
        this->mesh().owner().cdata(),
        reinterpret_cast<const double *>(this->internalField().cdata()),
        reinterpret_cast<double *>(this->data())
    );
    devicePatchField<deviceField, T>::evaluate();
    return;
}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#ifdef have_cuda
template class Foam::deviceZeroGradientPatchField<Foam::cudaField, Foam::scalar>;
template class Foam::deviceZeroGradientPatchField<Foam::cudaField, Foam::vector>;
template class Foam::deviceZeroGradientPatchField<Foam::cudaField, Foam::tensor>;
#else
template class Foam::deviceZeroGradientPatchField<Foam::cpuField, Foam::scalar>;
template class Foam::deviceZeroGradientPatchField<Foam::cpuField, Foam::vector>;
template class Foam::deviceZeroGradientPatchField<Foam::cpuField, Foam::tensor>;
#endif

// ************************************************************************* //
