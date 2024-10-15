/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2018-2023 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "scalar.H"
#include "deviceGeometricFieldFunctions.H"

namespace Foam
{

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<typename typeOfMag<Type>::type, PatchField, GeoMesh>>
mag(const deviceGeometricField<Type, PatchField, GeoMesh>& fld)
{
    tmp<deviceGeometricField<typename typeOfMag<Type>::type, PatchField, GeoMesh>> tres
    (
        new deviceGeometricField<typename typeOfMag<Type>::type, PatchField, GeoMesh>
	(
	    "mag(" + fld.name() + ")", 
	    fld.mesh()
	)
    );

    deviceGeometricField<typename typeOfMag<Type>::type, PatchField, GeoMesh>& res = tres.ref();

    label numPatches = fld.boundaryField().numPatches();
    res.internalField() = mag(fld.internalField());
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        res.boundaryField()[patchi] = mag(fld.boundaryField()[patchi]);
    }

    return tres;
}

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>>
min(const deviceGeometricField<Type, PatchField, GeoMesh>& fld, const scalar s)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tres
    (
        new deviceGeometricField<Type, PatchField, GeoMesh>
        (
            "min(" + fld.name() + ", s)",
            fld.mesh()
        )
    );

    deviceGeometricField<Type, PatchField, GeoMesh>& res = tres.ref();

    label numPatches = fld.boundaryField().numPatches();
    res.internalField() = min(fld.internalField(), s);
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        res.boundaryField()[patchi] = min(fld.boundaryField()[patchi], s);
    }

    return tres;
}

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>>
max(const deviceGeometricField<Type, PatchField, GeoMesh>& fld, const scalar s)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tres
    (
        new deviceGeometricField<Type, PatchField, GeoMesh>
        (
            "min(" + fld.name() + ", s)",
            fld.mesh()
        )
    );

    deviceGeometricField<Type, PatchField, GeoMesh>& res = tres.ref();

    label numPatches = fld.boundaryField().numPatches();
    res.internalField() = max(fld.internalField(), s);
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        res.boundaryField()[patchi] = max(fld.boundaryField()[patchi], s);
    }

    return tres;
}

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>>
fpos0(const deviceGeometricField<Type, PatchField, GeoMesh>& fld)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tres
    (
        new deviceGeometricField<Type, PatchField, GeoMesh>
        (
            "fpos0(" + fld.name() + ")",
            fld.mesh()
        )
    );

    deviceGeometricField<Type, PatchField, GeoMesh>& res = tres.ref();

    label numPatches = fld.boundaryField().numPatches();
    res.internalField() = fpos0(fld.internalField());
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        res.boundaryField()[patchi] = fpos0(fld.boundaryField()[patchi]);
    }

    return tres;
}

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>>
fpos(const deviceGeometricField<Type, PatchField, GeoMesh>& fld)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tres
    (
        new deviceGeometricField<Type, PatchField, GeoMesh>
        (
            "fpos0(" + fld.name() + ")",
            fld.mesh()
        )
    );

    deviceGeometricField<Type, PatchField, GeoMesh>& res = tres.ref();

    label numPatches = fld.boundaryField().numPatches();
    res.internalField() = fpos(fld.internalField());
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        res.boundaryField()[patchi] = fpos(fld.boundaryField()[patchi]);
    }

    return tres;
}

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>>
fpos(const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& fld)
{
    return fpos(fld.ref());
}

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<typename outerProduct1<Type>::type, PatchField, GeoMesh>>
sqr(const deviceGeometricField<Type, PatchField, GeoMesh>& fld)
{
    tmp<deviceGeometricField<typename outerProduct1<Type>::type, PatchField, GeoMesh>> tres
    (
        new deviceGeometricField<typename outerProduct1<Type>::type, PatchField, GeoMesh>
        (
            "fpos0(" + fld.name() + ")",
            fld.mesh()
        )
    );

    deviceGeometricField<typename outerProduct1<Type>::type, PatchField, GeoMesh>& res = tres.ref();

    label numPatches = fld.boundaryField().numPatches();
    res.internalField() = sqr(fld.internalField());
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        res.boundaryField()[patchi] = sqr(fld.boundaryField()[patchi]);
    }

    return tres;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makedeviceVolFieldFunctions(Type)                                                                                     \
    template                                                                                                                  \
    Foam::tmp<Foam::deviceGeometricField<typename Foam::typeOfMag<Foam::Type>::type, Foam::fvPatchField, Foam::volMesh>>      \
    Foam::mag(const deviceGeometricField<Type, Foam::fvPatchField, Foam::volMesh>& fld);
  
template                                                                                
Foam::tmp<Foam::deviceGeometricField<typename Foam::outerProduct1<Foam::scalar>::type, Foam::fvPatchField, Foam::volMesh>>  
Foam::sqr(const deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& fld);

template
Foam::tmp<Foam::deviceGeometricField<typename Foam::outerProduct1<Foam::vector>::type, Foam::fvPatchField, Foam::volMesh>>
Foam::sqr(const deviceGeometricField<Foam::vector, Foam::fvPatchField, Foam::volMesh>& fld);

template
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>>
Foam::min(const deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& fld, const Foam::scalar s);

template
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>>
Foam::max(const deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& fld, const Foam::scalar s);

template
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>>
Foam::fpos0(const deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& fld);

template
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>>
Foam::fpos(const deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& fld);

template
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>>
Foam::fpos(const tmp<deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>>& fld);

#define makedeviceSurfaceFieldFunctions(Type)                                                                                     \
    template                                                                                                                      \
    Foam::tmp<Foam::deviceGeometricField<typename Foam::typeOfMag<Foam::Type>::type, Foam::fvsPatchField, Foam::surfaceMesh>>     \
    Foam::mag(const deviceGeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>& fld);
  
template                                                                                    
Foam::tmp<Foam::deviceGeometricField<typename Foam::outerProduct1<Foam::scalar>::type, Foam::fvsPatchField, Foam::surfaceMesh>> 
Foam::sqr(const deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>& fld);

template
Foam::tmp<Foam::deviceGeometricField<typename Foam::outerProduct1<Foam::vector>::type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::sqr(const deviceGeometricField<Foam::vector, Foam::fvsPatchField, Foam::surfaceMesh>& fld);

template
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::min(const deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>& fld, const Foam::scalar s);

template
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::max(const deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>& fld, const Foam::scalar s);    

template
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::fpos0(const deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>& fld);

template
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::fpos(const deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>& fld);

template
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::fpos(const tmp<deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>>& fld);

makedeviceVolFieldFunctions(scalar)
makedeviceVolFieldFunctions(vector)
makedeviceVolFieldFunctions(tensor)

makedeviceSurfaceFieldFunctions(scalar)
makedeviceSurfaceFieldFunctions(vector)
makedeviceSurfaceFieldFunctions(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// ************************************************************************* //

