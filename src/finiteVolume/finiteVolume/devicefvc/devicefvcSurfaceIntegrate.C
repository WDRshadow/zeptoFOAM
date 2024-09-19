/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

#include "devicefvcSurfaceIntegrate.H"
#include "fvMesh.H"
#include "extrapolatedCalculatedFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvc
{

#ifdef have_cuda
static devicefvcSurfaceIntegrateExecutor devicefvcSurfaceIntegrateExec = cudafvcSurfaceIntegrateExecutor();
#else
static devicefvcSurfaceIntegrateExecutor devicefvcSurfaceIntegrateExec = cpufvcSurfaceIntegrateExecutor();
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
surfaceIntegrate
(
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf
)
{
    // const fvMesh& mesh = ssf.mesh();

    tmp<deviceGeometricField<Type, fvPatchField, volMesh>> tvf
    (
        new deviceGeometricField<Type, fvPatchField, volMesh>
        (
            "surfaceIntegrate("+ssf.name()+')',
            ssf.mesh(),
            "zeroGradient"
        )
    );
    deviceGeometricField<Type, fvPatchField, volMesh>& vf = tvf.ref();

    surfaceIntegrate(tvf.ref(), ssf);
    vf.correctBoundaryConditions();

    return tvf;
}


template<class Type>
tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
surfaceIntegrate
(
    const tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>& tssf
)
{
    tmp<deviceGeometricField<Type, fvPatchField, volMesh>> tvf
    (
        devicefvc::surfaceIntegrate(tssf())
    );
    tssf.clear();
    return tvf;
}

template<class Type>
void surfaceIntegrate
(
    deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf
)
{
    const label nInternalFaces = vf.mesh().nInternalFaces();
    const deviceField<label>& owner = vf.mesh().owner();
    const deviceField<label>& neighbour = vf.mesh().neighbour();
    const deviceField<Type>& ssfi = ssf.internalField();
    deviceField<Type>& vfi = vf.internalField();

    std::visit
    (
        [
            nInternalFaces,
            &owner,
            &neighbour,
            &ssfi,
            &vfi
        ]
        (const auto& exec)
        {
            exec.template fvcSurfaceIntegrateInternal<Type>
            (
                nInternalFaces,
                owner,
                neighbour,
                ssfi,
                vfi
            );
        },
        devicefvcSurfaceIntegrateExec
    );

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label beginFace = vf.mesh().boundaryMesh()[patchi].begin();
        const label patchSize = vf.mesh().boundaryMesh()[patchi].size();

        const deviceField<Type>& bssf =  ssf.boundaryField()[patchi];

        std::visit
        (
            [
                beginFace,
                patchSize,
                &owner,
                &bssf,
                &vfi
            ]
            (const auto& exec)
            {
                exec.template fvcSurfaceIntegrateBoundary<Type>
                (
                    beginFace,
                    patchSize,
                    owner,
                    bssf,
                    vfi
                );
            },
            devicefvcSurfaceIntegrateExec
        );

    }

    // We use V() instead of Vsc()
    vf /= vf.mesh().V();
}

template<class Type>
tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
surfaceSum
(
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf
)
{   
    const deviceMesh& mesh = ssf.mesh();

    tmp<deviceGeometricField<Type, fvPatchField, volMesh>> tvf
    (
        new deviceGeometricField<Type, fvPatchField, volMesh>
        (
            "surfaceSum("+ssf.name()+')',
            mesh,
            Zero
        )
    );
    deviceGeometricField<Type, fvPatchField, volMesh>& vf = tvf.ref();

    std::visit([&mesh,&ssf,&vf](const auto& exec)
               {exec.template fvcSurfaceSumInteral<Type>
                (
                    mesh.nInternalFaces(),
                    mesh.owner(),
                    mesh.neighbour(),
                    ssf.internalField(),
                    vf.internalField()
                );
               },
               devicefvcSurfaceIntegrateExec);

    forAll(mesh.boundaryMesh(), patchi)
    {
        const devicePatch& boundaryMeshPatch = mesh.boundaryMesh()[patchi];
        const deviceField<label> pFaceCells
        (
            boundaryMeshPatch.size(),
            &(mesh.owner().cdata()[boundaryMeshPatch.begin()])
        );

        const devicePatchField<Type>& pssf = ssf.boundaryField()[patchi];

        std::visit([&pFaceCells, &pssf, &vf](const auto& exec)
                  {exec.template fvcSurfaceSumBoundary<Type>(pFaceCells, pssf, vf.internalField());},
                  devicefvcSurfaceIntegrateExec);
    }

    vf.correctBoundaryConditions();

    return tvf;
}


template<class Type>
tmp<deviceGeometricField<Type, fvPatchField, volMesh>> surfaceSum
(
    const tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>& tssf
)
{
    tmp<deviceGeometricField<Type, fvPatchField, volMesh>> tvf = surfaceSum(tssf());
    tssf.clear();
    return tvf;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}  // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
