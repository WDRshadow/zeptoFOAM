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

#include "deviceLinearUpwind.H"
#include "fvMesh.H"

#ifdef have_cuda
template<class Type> Foam::deviceLinearUpwindExecutor
Foam::deviceLinearUpwind<Type>::exec_ = cudaLinearUpwindExecutor();
#else
template<class Type> Foam::deviceLinearUpwindExecutor
Foam::deviceLinearUpwind<Type>::exec_ = cpuLinearUpwindExecutor();
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::deviceGeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::deviceLinearUpwind<Type>::correction
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    // const fvMesh& mesh = this->mesh();

    NotImplemented;
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tsfCorr
    (
        new deviceGeometricField<Type, fvsPatchField, surfaceMesh>
        (
            "linearUpwind::correction(" + vf.name() + ')',
            vf.mesh()
        )
    );

    /* GeometricField<Type, fvsPatchField, surfaceMesh>& sfCorr = tsfCorr.ref();

    const surfaceScalarField& faceFlux = this->faceFlux_;

    const labelList& owner = mesh.owner();
    const labelList& neighbour = mesh.neighbour();

    const volVectorField& C = mesh.C();
    const surfaceVectorField& Cf = mesh.Cf();

    tmp<fv::gradScheme<scalar>> gradScheme_
    (
        fv::gradScheme<scalar>::New
        (
            mesh,
            mesh.gradScheme(gradSchemeName_)
        )
    );

    for (direction cmpt = 0; cmpt < pTraits<Type>::nComponents; cmpt++)
    {
        tmp<volVectorField> tgradVf =
            gradScheme_().grad(vf.component(cmpt), gradSchemeName_);

        const volVectorField& gradVf = tgradVf();

        forAll(faceFlux, facei)
        {
            const label celli =
                (faceFlux[facei] > 0) ? owner[facei] : neighbour[facei];

            setComponent(sfCorr[facei], cmpt) =
                (Cf[facei] - C[celli]) & gradVf[celli];
        }

        typename GeometricField<Type, fvsPatchField, surfaceMesh>::
            Boundary& bSfCorr = sfCorr.boundaryFieldRef();

        forAll(bSfCorr, patchi)
        {
            fvsPatchField<Type>& pSfCorr = bSfCorr[patchi];

            if (pSfCorr.coupled())
            {
                const labelUList& pOwner = mesh.boundary()[patchi].faceCells();
                const vectorField& pCf = Cf.boundaryField()[patchi];
                const scalarField& pFaceFlux = faceFlux.boundaryField()[patchi];

                const vectorField pGradVfNei
                (
                    gradVf.boundaryField()[patchi].patchNeighbourField()
                );

                // Build the d-vectors
                const vectorField pd
                (
                    Cf.boundaryField()[patchi].patch().delta()
                );

                forAll(pOwner, facei)
                {
                    label own = pOwner[facei];

                    if (pFaceFlux[facei] > 0)
                    {
                        setComponent(pSfCorr[facei], cmpt) =
                            (pCf[facei] - C[own])
                          & gradVf[own];
                    }
                    else
                    {
                        setComponent(pSfCorr[facei], cmpt) =
                            (pCf[facei] - pd[facei] - C[own])
                          & pGradVfNei[facei];
                    }
                }
            }
        }
    } */

    return tsfCorr;
}


template<>
Foam::tmp<Foam::deviceSurfaceVectorField>
Foam::deviceLinearUpwind<Foam::vector>::correction
(
    const deviceVolVectorField& vf
) const
{
    const fvMesh& mesh = this->mesh();

    tmp<deviceSurfaceVectorField> tsfCorr
    (
        new deviceSurfaceVectorField
        (
            "linearUpwind::correction(" + vf.name() + ')',
            vf.mesh()
        )
    );

    deviceSurfaceVectorField& sfCorr = tsfCorr.ref();
    deviceField<vector>& isfCorr = sfCorr.internalField();

    const deviceField<scalar>& ifaceFlux = this->faceFlux_.internalField();

    const deviceField<label>& owner = vf.mesh().owner();
    const deviceField<label>& neighbour = vf.mesh().neighbour();

    const deviceField<vector>& iC = vf.mesh().C().internalField();
    const deviceField<vector>& iCf = vf.mesh().Cf().internalField();

    tmp<fv::deviceGradScheme<vector>> gradScheme_
    (
        fv::deviceGradScheme<vector>::New
        (
            mesh,
            mesh.gradScheme(gradSchemeName_)
        )
    );

    tmp<deviceVolTensorField> tgradVf = gradScheme_().grad(vf, gradSchemeName_);
    const deviceVolTensorField& gradVf = tgradVf();
    const deviceField<tensor> igradVf = gradVf.internalField();

    std::visit
    (
        [
           &owner,
           &neighbour,
           &iC,
           &iCf,
           &ifaceFlux,
           &igradVf,
           &isfCorr
        ]
        (const auto& exec)
        {
            exec.computeSfCorrInternal
            (
                owner,
                neighbour,
                iC,
                iCf,
                ifaceFlux,
                igradVf,
                isfCorr
            );
         },
         exec_
    );

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        if (vf.boundaryField()[patchi].coupled())
        {
            const label beginFace = vf.mesh().boundaryMesh()[patchi].begin();
            const deviceField<tensor>& pGradVfNei = gradVf.boundaryField()[patchi].patchNeighbourField();
            const deviceField<tensor>& pgradVf = gradVf.boundaryField()[patchi];
            const deviceField<vector>& pCf = vf.mesh().Cf().boundaryField()[patchi];
            const deviceField<scalar>& pfaceFlux = this->faceFlux_.boundaryField()[patchi];
            const deviceField<vector>& pd = vf.mesh().delta().boundaryField()[patchi];
            deviceField<vector>& psfCorr = sfCorr.boundaryField()[patchi];

            std::visit
            (
                [
                   beginFace,
                   &owner,
                   &iC,
                   &pCf,
                   &pd,
                   &pfaceFlux,
                   &igradVf,
                   &pgradVf,
                   &pGradVfNei,
                   &psfCorr
                ]
                (const auto& exec)
                {
                    exec.computeSfCorrBoundary
                    (
                        beginFace,
                        owner,
                        iC,
                        pCf,
                        pd,
                        pfaceFlux,
                        igradVf,
                        pgradVf,
                        pGradVfNei,
                        psfCorr
                    );
                 },
                 exec_
            );
        }
    }

    return tsfCorr;
}


namespace Foam
{
    makedeviceLimitedSurfaceInterpolationScheme(deviceLinearUpwind)
}

// ************************************************************************* //
