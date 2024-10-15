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

namespace Foam
{

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

// Return mag of each element in the field
template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<typename typeOfMag<Type>::type, PatchField, GeoMesh>>
mag(const deviceGeometricField<Type, PatchField, GeoMesh>& fld);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>>
min(const deviceGeometricField<Type, PatchField, GeoMesh>& fld, const scalar s);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>>
max(const deviceGeometricField<Type, PatchField, GeoMesh>& fld, const scalar s);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>>
fpos0(const deviceGeometricField<Type, PatchField, GeoMesh>& fld);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>>
fpos(const deviceGeometricField<Type, PatchField, GeoMesh>& fld);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>>
fpos(const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& fld);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<typename outerProduct1<Type>::type, PatchField, GeoMesh>>
sqr(const deviceGeometricField<Type, PatchField, GeoMesh>& fld);


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// ************************************************************************* //

