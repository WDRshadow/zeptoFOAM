/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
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

#include "fv.H"
#include "deviceSnGradScheme.H"
#include "deviceSurfaceField.H"
#include "deviceVolumeField.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
tmp<deviceSnGradScheme<deviceField, Type>> deviceSnGradScheme<deviceField, Type>::New
(
    const fvMesh& mesh,
    Istream& schemeData
)
{
    if (fv::debug)
    {
        InfoInFunction << "Constructing SnGradScheme<Type>" << endl;
    }

    if (schemeData.eof())
    {
        FatalIOErrorInFunction(schemeData)
            << "Discretisation scheme not specified"
            << nl << nl
            << "Valid schemes are :" << nl
            << MeshConstructorTablePtr_->sortedToc()
            << exit(FatalIOError);
    }

    const word schemeName(schemeData);

    auto* ctorPtr = MeshConstructorTable(schemeName);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            schemeData,
            "discretisation",
            schemeName,
            *MeshConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(mesh, schemeData);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
tmp<deviceSurfaceField<deviceField, Type>>
deviceSnGradScheme<deviceField, Type>::snGrad
(
    const deviceVolumeField<deviceField, Type>& vf,
    const deviceSurfaceField<deviceField, scalar>& tdeltaCoeffs,
    const word& snGradName
)
{
    // const fvMesh& mesh = vf.mesh();

    // construct GeometricField<Type, fvsPatchField, surfaceMesh>
    tmp<deviceSurfaceField<deviceField, Type>> tsf
    (
       new deviceSurfaceField<deviceField, Type>
        (
            vf.name(),
            vf.mesh()
        )
    );
    /*GeometricField<Type, fvsPatchField, surfaceMesh>& ssf = tsf.ref();
    ssf.setOriented();

    // set reference to difference factors array
    const scalarField& deltaCoeffs = tdeltaCoeffs();

    // owner/neighbour addressing
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();

    forAll(owner, facei)
    {
        ssf[facei] =
            deltaCoeffs[facei]*(vf[neighbour[facei]] - vf[owner[facei]]);
    }

    typename GeometricField<Type, fvsPatchField, surfaceMesh>::
        Boundary& ssfbf = ssf.boundaryFieldRef();

    forAll(vf.boundaryField(), patchi)
    {
        const fvPatchField<Type>& pvf = vf.boundaryField()[patchi];

        if (pvf.coupled())
        {
            ssfbf[patchi] = pvf.snGrad(tdeltaCoeffs().boundaryField()[patchi]);
        }
        else
        {
            ssfbf[patchi] = pvf.snGrad();
        }
    }*/

    return tsf;
}


template<template<class> class deviceField, class Type>
tmp<deviceSurfaceField<deviceField, Type>>
deviceSnGradScheme<deviceField, Type>::sndGrad
(
    const deviceVolumeField<deviceField, Type>& vf,
    const word& sndGradName
)
{
    return snGrad(vf, vf.mesh().deltaCoeffs(), sndGradName); // TODO: nonOrtho
}


template<template<class> class deviceField, class Type>
tmp<deviceSurfaceField<deviceField, Type>>
deviceSnGradScheme<deviceField, Type>::snGrad
(
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    tmp<deviceSurfaceField<deviceField, Type>> tsf
    (
        snGrad(vf, deltaCoeffs(vf))
    );


    /*tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> tsf
    (
        snGrad(vf, deltaCoeffs(vf))
    );

    if (corrected())
    {
        tsf.ref() += correction(vf);
    }*/

    return tsf;
}


template<template<class> class deviceField, class Type>
tmp<deviceSurfaceField<deviceField, Type>>
deviceSnGradScheme<deviceField, Type>::snGrad
(
    const tmp<deviceVolumeField<deviceField, Type>>& tvf
) const
{
    tmp<deviceSurfaceField<deviceField, Type>> tsf
    (
        snGrad(tvf())
    );

    tsf.clear();
    return tsf;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::fv::deviceSnGradScheme<Foam::cudaField, Foam::scalar>;
template class Foam::fv::deviceSnGradScheme<Foam::cudaField, Foam::vector>;
#else
template class Foam::fv::deviceSnGradScheme<Foam::cpuField, Foam::scalar>;
template class Foam::fv::deviceSnGradScheme<Foam::cpuField, Foam::vector>;
#endif

// ************************************************************************* //
