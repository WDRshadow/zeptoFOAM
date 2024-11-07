/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2022 OpenCFD Ltd.
    Copyright (C) 2023-2024 Cineca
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

#include "devicenutUSpaldingWallFunctionFvPatchScalarField.H"
#include "deviceturbulenceModel.H"
#include "deviceGeometricField.H"
#include "deviceMesh.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

#ifdef have_cuda
Foam::deviceNutUSpaldingWFExecutor Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::exec_ = cudaNutUSpaldingWFExecutor();
#else
Foam::deviceNutUSpaldingWFExecutor Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::exec_ = cpuNutUSpaldingWFExecutor();
#endif

namespace Foam
{

defineTypeNameAndDebug
(
    devicenutUSpaldingWallFunctionFvPatchScalarField,
    0
);

typedef devicePatchField<scalar> devicePatchScalarField;

addToRunTimeSelectionTable
(
    devicePatchScalarField,
    devicenutUSpaldingWallFunctionFvPatchScalarField,
    word
);

addToRunTimeSelectionTable
(
    devicePatchScalarField,
    devicenutUSpaldingWallFunctionFvPatchScalarField,
    word2
);

addToRunTimeSelectionTable
(
    devicePatchScalarField,
    devicenutUSpaldingWallFunctionFvPatchScalarField,
    word3
);

}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::tmp<Foam::deviceScalarField>
Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::calcNut() const
{
    const label patchi = patch().index();

    // WARNING: ASSUMING EMPTY GROUP
    const deviceturbulenceModel& turbModel = this->mesh().openFoamMesh().thisDb().lookupObject<deviceturbulenceModel>
    (
        IOobject::groupName
        (
            deviceturbulenceModel::propertiesName,
            ""
        )
    );

    const devicePatchField<vector>& Uw = U(turbModel).boundaryField()[patchi];
    const tmp<deviceField<vector>> tsnGradU = Uw.snGrad();
    const deviceField<vector>& snGradU = tsnGradU();
    const tmp<deviceField<scalar>> tmagGradU = mag(snGradU);
    const deviceField<scalar>& magGradU = tmagGradU();

    const tmp<deviceField<scalar>> tnuw = turbModel.nu()().boundaryField()[patchi];
    const deviceField<scalar>& nuw = tnuw();

    deviceField<scalar> err(patch().size());

    // Calculate new viscosity
    tmp<deviceField<scalar>> tnutw = tmp<deviceField<scalar>>::New(patch().size(), Zero);
    deviceField<scalar>& nutw = tnutw.ref();

    const tmp<deviceField<scalar>> tUTau(calcUTau(magGradU));
    const deviceField<scalar>& UTau = tUTau.ref();

    std::visit
    (
        [
            &UTau,
            &magGradU,
            &nuw,
            &nutw
        ]
        (const auto& exec)
        {
            exec.calcNut
            (
                UTau,
                magGradU,
                nuw,
                nutw
            );
        },
        exec_
    );

    if (tolerance_ != 0.01)
    {
        const label& tolerance = this->tolerance_;
        const deviceField<scalar>& patchField = *this;

        // Run ut for one iteration
        tmp<deviceField<scalar>> tUTau(calcUTau(magGradU, 1, err));
        deviceField<scalar>& UTau = tUTau.ref();

        // User-specified tolerance. Find out if current nut already satisfies
        // eqns.

        // Preserve nutw if the initial error (err) already lower than the
        // tolerance.
        std::visit
        (
            [
                tolerance,
                &err,
                &patchField,
                &nutw
            ]
            (const auto& exec)
            {
                exec.calcNutTol
                (
                    tolerance,
                    err,
                    patchField,
                    nutw
                );
            },
            exec_
        );

    }
    return tnutw;
}


Foam::tmp<Foam::deviceScalarField>
Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::calcUTau
(
    const deviceScalarField& magGradU
) const
{
    deviceField<scalar> err(patch().size());
    return calcUTau(magGradU, maxIter_, err);
}


Foam::tmp<Foam::deviceScalarField>
Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::calcUTau
(
    const deviceScalarField& magGradU,
    const label maxIter,
    deviceScalarField& err
) const
{
    const label patchi = patch().index();

    // WARNING: ASSUMING EMPTY GROUP
    const deviceturbulenceModel& turbModel = this->mesh().openFoamMesh().thisDb().lookupObject<deviceturbulenceModel>
    (
        IOobject::groupName
        (
            deviceturbulenceModel::propertiesName,
            ""
        )
    );


    const deviceField<scalar>& y = turbModel.y()[patchi]();

    const devicePatchField<vector>& Uw = U(turbModel).boundaryField()[patchi];

    const tmp<deviceField<vector>> tUwpif = Uw.patchInternalField();
    const deviceField<vector>& Uwpif = tUwpif();
    const tmp<deviceField<vector>> tdeltaUw = Uwpif - Uw;
    const deviceField<vector>& deltaUw = tdeltaUw();
    const tmp<deviceField<scalar>> tmagUp = mag(deltaUw);
    const deviceField<scalar>& magUp = tmagUp();

    const tmp<deviceField<scalar>> tnuw = turbModel.nu()().boundaryField()[patchi];
    const deviceField<scalar>& nuw = tnuw();

    const scalar kappa = wallCoeffs_.kappa();
    const scalar E = wallCoeffs_.E();

    const deviceField<scalar>& nutw = *this;

    auto tuTau = tmp<deviceField<scalar>>::New(patch().size(), Zero);
    auto& uTau = tuTau.ref();

    const scalar& tolerance = this->tolerance_;

    err = 0.0;

    std::visit
    (
        [
            tolerance,
            maxIter,
            kappa,
            E,
            &nutw,
            &nuw,
            &magGradU,
            &magUp,
            &y,
            &err,
            &uTau
        ]
        (const auto& exec)
        {
            exec.calcUTau
            (
                tolerance,
                maxIter,
                kappa,
                E,
                nutw,
                nuw,
                magGradU,
                magUp,
                y,
                err,
                uTau
            );
        },
        exec_
    );

    return tuTau;
}


void Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::writeLocalEntries
(
    Ostream& os
) const
{
    os.writeEntryIfDifferent<label>("maxIter", 10, maxIter_);
    os.writeEntryIfDifferent<scalar>("tolerance", 0.01, tolerance_);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::devicenutUSpaldingWallFunctionFvPatchScalarField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const scalar* srcData
)
:
    devicenutWallFunctionFvPatchScalarField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    ),
    maxIter_(10),
    tolerance_(0.01)
{
}

Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::devicenutUSpaldingWallFunctionFvPatchScalarField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const dictionary& dict,
    const scalar* srcData
)
:
    devicenutWallFunctionFvPatchScalarField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
	dict,
        srcData
    ),
    maxIter_(dict.getOrDefault("maxIter", 10)),
    tolerance_(dict.getOrDefault("tolerance", 0.01))
{
}

Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::devicenutUSpaldingWallFunctionFvPatchScalarField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const scalar value
)
:
    devicenutWallFunctionFvPatchScalarField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    ),
    maxIter_(10),
    tolerance_(0.01)
{
}

Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::
devicenutUSpaldingWallFunctionFvPatchScalarField
(
    const devicenutUSpaldingWallFunctionFvPatchScalarField& wfpsf
)
:
    devicenutWallFunctionFvPatchScalarField(wfpsf),
    maxIter_(wfpsf.maxIter_),
    tolerance_(wfpsf.tolerance_)
{
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::
~devicenutUSpaldingWallFunctionFvPatchScalarField()
{
    //if (debug)
    //{
    //    Info<< "nutUSpaldingWallFunctionFvPatchScalarField :"
    //        << " total invocations:"
    //        << returnReduce(invocations_, sumOp<label>())
    //        << " total iterations:"
    //        << returnReduce(iterations_, sumOp<label>())
    //        << " total non-convergence:"
    //        << returnReduce(nonconvergence_, sumOp<label>())
    //        << " total non-trivial:"
    //        << returnReduce(nontrivial_, sumOp<label>())
    //        << endl;
    //}
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

//Foam::tmp<Foam::deviceScalarField>
//Foam::devicenutUSpaldingWallFunctionFvPatchScalarField::yPlus() const
//{
//    const label patchi = patch().index();
//
//    // WARNING: ASSUMING EMPTY GROUP
//    const auto& turbModel = db().lookupObject<turbulenceModel>
//    (
//        IOobject::groupName
//        (
//            turbulenceModel::propertiesName,
//            ""
//        )
//    );
//
//    const scalarField& y = turbModel.y()[patchi];
//
//    const fvPatchVectorField& Uw = U(turbModel).boundaryField()[patchi];
//
//    const tmp<scalarField> tnuw = turbModel.nu(patchi);
//    const scalarField& nuw = tnuw();
//
//    return y*calcUTau(mag(Uw.snGrad()))/nuw;
//}


//void Foam::nutUSpaldingWallFunctionFvPatchScalarField::write
//(
//    Ostream& os
//) const
//{
//    nutWallFunctionFvPatchScalarField::write(os);
//    writeLocalEntries(os);
//    fvPatchField<scalar>::writeValueEntry(os);
//}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//namespace Foam
//{
//    makePatchTypeField
//    (
//        fvPatchScalarField,
//        nutUSpaldingWallFunctionFvPatchScalarField
//    );
//}
//

// ************************************************************************* //
