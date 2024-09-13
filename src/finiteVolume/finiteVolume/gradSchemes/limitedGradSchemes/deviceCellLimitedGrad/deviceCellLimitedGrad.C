/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2018 OpenFOAM Foundation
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

#include "deviceCellLimitedGrad.H"
#include "deviceGaussGrad.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef have_cuda
template<class Type>Foam::fv::deviceCellLimitedGradExecutor
Foam::fv::deviceCellLimitedGrad<Type>::exec_ = cudaCellLimitedGradExecutor();
#else
template<class Type>Foam::fv::deviceCellLimitedGradExecutor
Foam::fv::deviceCellLimitedGrad<Type>::exec_ = cpuCellLimitedGradExecutor();
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


template<class Type>
void Foam::fv::deviceCellLimitedGrad<Type>::limitGradient
(
    const deviceField<scalar>& limiter,
    deviceField<vector>& gIf
) const
{
    gIf *= limiter;
}


template<class Type>
void Foam::fv::deviceCellLimitedGrad<Type>::limitGradient
(
    const deviceField<vector>& limiter,
    deviceField<tensor>& gIf
) const
{

    std::visit([&limiter, &gIf](const auto& exec)
               { exec.limitGradient(limiter, gIf); },
                 exec_);
}


template<class Type>
Foam::tmp
<
    Foam::deviceGeometricField
    <
        typename Foam::outerProduct<Foam::vector, Type>::type,
        Foam::fvPatchField,
        Foam::volMesh
    >
>
Foam::fv::deviceCellLimitedGrad<Type>::calcGrad
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vsf,
    const word& name
) const
{
    tmp
    <
        deviceGeometricField
        <typename outerProduct<vector, Type>::type, fvPatchField, volMesh>
    > tGrad = basicGradScheme_().calcGrad(vsf, name);

    if (k_ < SMALL)
    {
        return tGrad;
    }

    deviceGeometricField
    <
        typename outerProduct<vector, Type>::type,
        fvPatchField,
        volMesh
    >& g = tGrad.ref();

    const label nFaces = vsf.mesh().nInternalFaces();
    const deviceField<label>& owner = vsf.mesh().owner();
    const deviceField<label>& neighbour = vsf.mesh().neighbour();

    const deviceVolVectorField& C = vsf.mesh().C();
    const deviceSurfaceVectorField& Cf = vsf.mesh().Cf();

    const deviceField<Type>& ivsf = vsf.internalField();

    deviceField<Type> maxVsf(vsf.internalField());
    deviceField<Type> minVsf(vsf.internalField());

    std::visit([nFaces, &owner, &neighbour, &ivsf, &maxVsf, &minVsf](const auto& exec)
               { exec.computeMaxMinVsfInternal(nFaces, owner, neighbour, ivsf, maxVsf, minVsf); },
                 exec_);

    label numPatches = vsf.boundaryField().numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        const devicePatchField<Type>& psf = vsf.boundaryField()[patchi];
        const label beginFace = vsf.mesh().boundaryMesh()[patchi].begin();
        const label nPatchFaces = vsf.mesh().boundaryMesh()[patchi].size();

        if (psf.coupled())
        {
            const tmp<deviceField<Type>> tpsfNei = psf.patchNeighbourField();
            const deviceField<Type>& psfNei = tpsfNei();

            std::visit([beginFace, nPatchFaces, &owner, &psfNei, &maxVsf, &minVsf](const auto& exec)
                       { exec.computeMaxMinVsfBoundary(beginFace, nPatchFaces, owner, psfNei, maxVsf, minVsf); },
                         exec_);
        }
        else
        {
            std::visit([beginFace, nPatchFaces, &owner, &psf, &maxVsf, &minVsf](const auto& exec)
                       { exec.computeMaxMinVsfBoundary(beginFace, nPatchFaces, owner, psf, maxVsf, minVsf); },
                         exec_);
        }
    }

    maxVsf -= vsf.internalField();
    minVsf -= vsf.internalField();

    if (k_ < 1.0)
    {
        deviceField<Type> diffMaxMin = maxVsf - minVsf;
        deviceField<Type> maxMinVsf = (1.0/k_ - 1.0) * diffMaxMin;
        maxVsf += maxMinVsf;
        minVsf -= maxMinVsf;
    }

    // Create limiter initialized to 1
    // Note: the limiter is not permitted to be > 1
    deviceField<Type> limiter(vsf.internalField().size(), pTraits<Type>::one);

    const deviceField<vector>& iCf = Cf.internalField();
    const deviceField<vector>& iC = C.internalField();
    deviceField<typename outerProduct<vector, Type>::type>& ig = g.internalField();

    std::visit
    (
        [
            nFaces,
            &owner,
            &neighbour,
            &iCf,
            &iC,
            &maxVsf,
            &minVsf,
            &ig,
            &limiter
        ](const auto& exec)
        {
            exec.limitFaceInternal
            (
                nFaces,
                owner,
                neighbour,
                iCf,
                iC,
                maxVsf,
                minVsf,
                ig,
                limiter
            );
        },
        exec_
    );

    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        const devicePatchField<Type>& psf = vsf.boundaryField()[patchi];
        const label beginFace = vsf.mesh().boundaryMesh()[patchi].begin();
        const deviceField<vector>& pCf = vsf.mesh().Cf().boundaryField()[patchi];
        const label nPatchFaces = vsf.mesh().boundaryMesh()[patchi].size();

        std::visit
        (
            [
                beginFace,
                nPatchFaces,
                &owner,
                &pCf,
                &iC,
                &maxVsf,
                &minVsf,
                &ig,
                &limiter
            ]
            (const auto& exec)
            {
                exec.limitFaceBoundary
                (
                    beginFace,
                    nPatchFaces,
                    owner,
                    pCf,
                    iC,
                    maxVsf,
                    minVsf,
                    ig,
                    limiter
                );
            },
            exec_
        );
    }

    /*if (fv::debug)
    {
        Info<< "gradient limiter for: " << vsf.name()
            << " max = " << gMax(limiter)
            << " min = " << gMin(limiter)
            << " average: " << gAverage(limiter) << endl;
    }*/

    limitGradient(limiter, g.internalField());
    g.correctBoundaryConditions();
    deviceGaussGrad<Type>::correctBoundaryConditions(vsf, g);

    return tGrad;
}


// ************************************************************************* //
