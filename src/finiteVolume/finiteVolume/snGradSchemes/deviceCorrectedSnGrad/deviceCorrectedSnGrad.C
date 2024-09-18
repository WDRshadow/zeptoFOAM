/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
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

#include "deviceCorrectedSnGrad.H"
#include "deviceGeometricField.H"
#include "deviceLinear.H"
#include "deviceGradScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceCorrectedSnGrad<Type>::fullGradCorrection
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    const fvMesh& mesh = vf.mesh().openFoamMesh();
    word gradSchemeName = "grad(" + vf.name() + ')';

    // construct GeometricField<Type, fvsPatchField, surfaceMesh>
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tssf =
        deviceLinear<typename outerProduct<vector, Type>::type>(mesh).dotInterpolate
        (
            vf.mesh().nonOrthCorrectionVectors(),
            deviceGradScheme<Type>::New
            (
                mesh,
                mesh.gradScheme(gradSchemeName)
            )().grad(vf, gradSchemeName)
        );

    tssf.ref().rename("snGradCorr(" + vf.name() + ')');

    return tssf;
}

template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceCorrectedSnGrad<Type>::correction
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    const deviceMesh& mesh = vf.mesh();

    // construct GeometricField<Type, fvsPatchField, surfaceMesh>
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tssf
    (
        new deviceGeometricField<Type, fvsPatchField, surfaceMesh>
        (
            "tssf",
            mesh
        )
    );
    deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf = tssf.ref();
    // ssf.setOriented(); TODO

    for (label cmpt = 0; cmpt < pTraits<Type>::nComponents; ++cmpt)
    {
        ssf.replace
        (
            cmpt,
            deviceCorrectedSnGrad<typename pTraits<Type>::cmptType>(mesh.openFoamMesh())
           .fullGradCorrection(vf.component(cmpt))
        );
    }

    return tssf;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * *  //

// ************************************************************************* //
