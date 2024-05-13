/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

#include "deviceSurfaceInterpolationScheme.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#define makeBaseDeviceSurfaceInterpolationScheme(Type) \
    typedef deviceSurfaceInterpolationScheme<Type>     \
    deviceSurfaceInterpolationScheme##Type;            \
                                                       \
    defineNamedTemplateTypeNameAndDebug                \
    (                                                  \
        deviceSurfaceInterpolationScheme##Type,        \
        0                                              \
    );                                                 \
                                                       \
    defineTemplateRunTimeSelectionTable                \
    (                                                  \
        deviceSurfaceInterpolationScheme##Type,        \
        Mesh                                           \
    );                                                 \
                                                       \
    defineTemplateRunTimeSelectionTable                \
    (                                                  \
        deviceSurfaceInterpolationScheme##Type,        \
        MeshFlux                                       \
    );


makeBaseDeviceSurfaceInterpolationScheme(scalar)
makeBaseDeviceSurfaceInterpolationScheme(vector)
makeBaseDeviceSurfaceInterpolationScheme(tensor)


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<>
Foam::tmp
<
    Foam::deviceGeometricField
    <
        typename Foam::innerProduct<Foam::vector, Foam::scalar>::type,
        Foam::fvsPatchField,
        Foam::surfaceMesh
    >
>
Foam::deviceSurfaceInterpolationScheme<Foam::scalar>::dotInterpolate
(
    const deviceSurfaceVectorField& Sf,
    const deviceGeometricField<scalar, fvPatchField, volMesh>&
) const
{
    NotImplemented;

    return
        tmp
        <
            deviceGeometricField
            <
                typename innerProduct<vector, scalar>::type,
                fvsPatchField,
                surfaceMesh
            >
        >
        (
            deviceGeometricField
            <
                typename innerProduct<vector, scalar>::type,
                fvsPatchField,
                surfaceMesh
            >("Null", Sf.mesh())
        );
}


// ************************************************************************* //
