/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2012-2016 OpenFOAM Foundation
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

#include "deviceBoundedConvectionScheme.H"
#include "devicefvcSurfaceIntegrate.H"
#include "deviceFvMatricesFwd.H"
#include "deviceFvMatrix.H"
#include "devicefvmSup.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
const deviceConvectionScheme<Type>& deviceBoundedConvectionScheme<Type>::scheme() const
{
    return scheme_();
}


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceBoundedConvectionScheme<Type>::interpolate
(
    const deviceSurfaceScalarField& phi,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    return scheme_().interpolate(phi, vf);
}


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceBoundedConvectionScheme<Type>::flux
(
    const deviceSurfaceScalarField& faceFlux,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    return scheme_().flux(faceFlux, vf);
}


template<class Type>
tmp<deviceFvMatrix<Type>>
deviceBoundedConvectionScheme<Type>::fvmDiv
(
    const deviceSurfaceScalarField& faceFlux,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    return
        scheme_().fvmDiv(faceFlux, vf)
      - devicefvm::Sp(devicefvc::surfaceIntegrate(faceFlux), vf);
}


template<class Type>
tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
deviceBoundedConvectionScheme<Type>::fvcDiv
(
    const deviceSurfaceScalarField& faceFlux,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    return
        scheme_().fvcDiv(faceFlux, vf)
      - devicefvc::surfaceIntegrate(faceFlux)*vf;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
