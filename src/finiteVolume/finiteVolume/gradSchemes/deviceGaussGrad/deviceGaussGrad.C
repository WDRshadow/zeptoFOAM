/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2018-2021 OpenCFD Ltd.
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

#include "deviceGaussGrad.H"
#include "kernels.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef have_cuda
template<class Type>Foam::fv::deviceGaussGradExecutor Foam::fv::deviceGaussGrad<Type>::exec_ = cudaGaussGradExecutor();
#else
template<class Type>Foam::fv::deviceGaussGradExecutor Foam::fv::deviceGaussGrad<Type>::exec_ = cpuGaussGradExecutor();
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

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
Foam::fv::deviceGaussGrad<Type>::calcGrad
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vsf,
    const word& name
) const
{
    typedef typename outerProduct<vector, Type>::type GradType;
    typedef deviceGeometricField<GradType, fvPatchField, volMesh> GradFieldType;

    tmp<GradFieldType> tgGrad
    (
        gradf(tinterpScheme_().interpolate(vsf), name)
    );
    GradFieldType& gGrad = tgGrad.ref();

    correctBoundaryConditions(vsf, gGrad);

    return tgGrad;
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
Foam::fv::deviceGaussGrad<Type>::gradf
(
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf,
    const word& name
)
{
    typedef typename outerProduct<vector, Type>::type GradType;
    typedef deviceGeometricField<GradType, fvPatchField, volMesh> GradFieldType;

    const deviceMesh& mesh = ssf.mesh();

    tmp<GradFieldType> tgGrad
    (
        new GradFieldType
        (
            name,
            mesh,
            "zeroGradient"
        )
    );

    GradFieldType& gGrad = tgGrad.ref();

    const label nFaces = ssf.mesh().nInternalFaces();

    const deviceField<label>& owner = ssf.mesh().owner();
    const deviceField<label>& neighbour = ssf.mesh().neighbour();
    const deviceField<vector>& Sf = ssf.mesh().Sf().internalField();

    const deviceField<Type>& issf = ssf.internalField();
    deviceField<GradType>& igGrad = gGrad.internalField();

    std::visit
    (
        [
            nFaces,
            &owner,
            &neighbour,
            &Sf,
            &issf,
            &igGrad
        ]
        (const auto& exec)
        {
            exec.template computeGaussGradInternal<Type>
            (
                nFaces,
                owner,
                neighbour,
                Sf,
                issf,
                igGrad
            );
        },
        exec_
    );
    deviceSynchronize();

    const label numPatches = ssf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        const label beginFace = ssf.mesh().boundaryMesh()[patchi].begin();
        const label patchSize = ssf.mesh().boundaryMesh()[patchi].size();

        const deviceField<vector>& pSf = ssf.mesh().Sf().boundaryField()[patchi];

        const deviceField<Type>& pssf = ssf.boundaryField()[patchi];
        const bool sync = ((patchi + 1) == numPatches);

        std::visit
        (
            [
                beginFace,
                patchSize,
                &owner,
                &pSf,
                &pssf,
                &igGrad
            ]
            (const auto& exec)
            {
                exec.template computeGaussGradBoundary<Type>
                (
                    beginFace,
                    patchSize,
                    owner,
                    pSf,
                    pssf,
                    igGrad
                );
            },
            exec_
        );

    }
    deviceSynchronize();

    gGrad.internalField() /= ssf.mesh().V();

    gGrad.correctBoundaryConditions();

    return tgGrad;
}

template<class Type>
void Foam::fv::deviceGaussGrad<Type>::correctBoundaryConditions
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vsf,
    deviceGeometricField
    <
        typename outerProduct<vector, Type>::type,
        Foam::fvPatchField,
        Foam::volMesh
    >& gGrad
)
{
    auto& gGradbf = gGrad.boundaryField();

    for (label patchi=0; patchi < vsf.boundaryField().numPatches(); ++patchi)
    {
        if (!vsf.boundaryField()[patchi].coupled())
        {
            const tmp<deviceField<Type>> tsnGrad = tmp<deviceField<Type>>::New(vsf.boundaryField()[patchi].snGrad());
            const deviceField<Type>& snGrad = tsnGrad();
            deviceField<typename outerProduct<vector, Type>::type>& pgGradbf = gGradbf[patchi];

            const deviceField<vector>& Sf = vsf.mesh().Sf().boundaryField()[patchi];
            const deviceField<scalar>& magSf  = vsf.mesh().magSf().boundaryField()[patchi];

            const label patchSize = vsf.mesh().boundaryMesh()[patchi].size();

            std::visit
            (
                [
                    patchSize,
                    &Sf,
                    &magSf,
                    &snGrad,
                    &pgGradbf
                ]
                (const auto& exec)
                {
                    exec.template correctGaussGradBoundary<Type>
                    (
                        patchSize,
                        Sf,
                        magSf,
                        snGrad,
                        pgGradbf
                    );
                },
            exec_
            );
            deviceSynchronize();

        }
    }
}

// ************************************************************************* //
