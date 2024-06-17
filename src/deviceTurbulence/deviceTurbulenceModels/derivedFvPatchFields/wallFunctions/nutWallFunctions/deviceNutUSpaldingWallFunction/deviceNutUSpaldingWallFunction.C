/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2022 OpenCFD Ltd.
    Copyright (C) 2023-2024 CINECA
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

#include "deviceNutUSpaldingWallFunction.H"
#include "deviceTurbulenceModel.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

#ifdef have_cuda
Foam::deviceNutUSpaldingWallFunctionExecutor Foam::deviceNutUSpaldingWallFunction::exec_ = cudaNutUSpaldingWallFunctionExecutor();
#else
Foam::deviceNutUSpaldingWallFunctionExecutor Foam::deviceNutUSpaldingWallFunction::exec_ = cpuNutUSpaldingWallFunctionExecutor();
#endif

// Sample executor call
/* std::visit([this, &otherArguments](const auto& exec)
               { exec.FunctionName(*this, otherArguments); },
                 exec_); */

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::tmp<Foam::deviceField<Foam::scalar>>
Foam::deviceNutUSpaldingWallFunction::calcNut() const
{
    const label patchi = patch().index();

    const auto& turbModel = this->turbModel();
    // const auto& turbModel = db().lookupObject<turbulenceModel>
    // (
    //     IOobject::groupName
    //     (
    //         turbulenceModel::propertiesName,
    //         internalField().group()
    //     )
    // );

    const devicePatchField<vector>& Uw = U(turbModel).boundaryField()[patchi];
    const tmp<deviceField<vector>> tsnGradU = Uw.snGrad();
    const deviceField<vector>& snGradU = tsnGradU();
    const tmp<deviceField<scalar>> tmagGradU = mag(snGradU);
    const deviceField<scalar>& magGradU = tmagGradU();

    const tmp<deviceField<scalar>> tnuw = turbModel.nu()().boundaryField()[patchi];
    const deviceField<scalar>& nuw = tnuw();


    // Calculate new viscosity
    tmp<deviceField<scalar>> tnutw = tmp<deviceField<scalar>>::New(patch().size(), Zero);
    /* (
        max
        (
            scalar(0),
            sqr(calcUTau(magGradU))/(magGradU + ROOTVSMALL) - nuw
        )
    );

    if (tolerance_ != 0.01)
    {
        // User-specified tolerance. Find out if current nut already satisfies
        // eqns.

        // Run ut for one iteration
        deviceField<scalar> err;
        tmp<deviceField<scalar>> UTau(calcUTau(magGradU, 1, err));

        // Preserve nutw if the initial error (err) already lower than the
        // tolerance.

        deviceField<scalar>& nutw = tnutw.ref();
        forAll(err, facei)
        {
            if (err[facei] < tolerance_)
            {
                nutw[facei] = this->operator[](facei);
            }
        }
    } */
    return tnutw;
}


Foam::tmp<Foam::deviceField<Foam::scalar>>
Foam::deviceNutUSpaldingWallFunction::calcUTau
(
    const deviceField<scalar>& magGradU
) const
{
    deviceField<scalar> err;
    return calcUTau(magGradU, maxIter_, err);
}


Foam::tmp<Foam::deviceField<Foam::scalar>>
Foam::deviceNutUSpaldingWallFunction::calcUTau
(
    const deviceField<scalar>& magGradU,
    const label maxIter,
    deviceField<scalar>& err
) const
{
    const label patchi = patch().index();

    const auto& turbModel = this->turbModel();
    // const auto& turbModel = db().lookupObject<turbulenceModel>
    // (
    //     IOobject::groupName
    //     (
    //         turbulenceModel::propertiesName,
    //         internalField().group()
    //     )
    // );

    // const deviceField<scalar>& y = turbModel.y()[patchi];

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

    // err.setSize(uTau.size());
    err = 0.0;

    /* forAll(uTau, facei)
    {
        scalar ut = sqrt((nutw[facei] + nuw[facei])*magGradU[facei]);
        // Note: for exact restart seed with laminar viscosity only:
        //scalar ut = sqrt(nuw[facei]*magGradU[facei]);

        if (ROOTVSMALL < ut)
        {
            int iter = 0;

            do
            {
                const scalar kUu = min(kappa*magUp[facei]/ut, scalar(50));
                const scalar fkUu = exp(kUu) - 1 - kUu*(1 + 0.5*kUu);

                const scalar f =
                    - ut*y[facei]/nuw[facei]
                    + magUp[facei]/ut
                    + 1.0/E*(fkUu - 1.0/6.0*kUu*sqr(kUu));

                const scalar df =
                    y[facei]/nuw[facei]
                  + magUp[facei]/sqr(ut)
                  + 1.0/E*kUu*fkUu/ut;

                const scalar uTauNew = ut + f/df;
                err[facei] = mag((ut - uTauNew)/ut);
                ut = uTauNew;

                //iterations_++;

            } while
            (
                ut > ROOTVSMALL
             && err[facei] > tolerance_
             && ++iter < maxIter
            );

            uTau[facei] = max(scalar(0), ut);

            //invocations_++;
            //if (iter > 1)
            //{
            //    nontrivial_++;
            //}
            //if (iter >= maxIter_)
            //{
            //    nonconvergence_++;
            //}
        }
    } */

    return tuTau;
}


/* void Foam::deviceNutUSpaldingWallFunction::writeLocalEntries
(
    Ostream& os
) const
{
    os.writeEntryIfDifferent<label>("maxIter", 10, maxIter_);
    os.writeEntryIfDifferent<scalar>("tolerance", 0.01, tolerance_);
} */


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::deviceNutUSpaldingWallFunction::
deviceNutUSpaldingWallFunction
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const scalar* srcData
)
:
    deviceNutWallFunction
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    ),
    maxIter_(10),
    tolerance_(0.01)
    //invocations_(0),
    //nontrivial_(0),
    //nonconvergence_(0),
    //iterations_(0)
{}


Foam::deviceNutUSpaldingWallFunction::
deviceNutUSpaldingWallFunction
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const scalar value
)
:
    deviceNutWallFunction
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    ),
    maxIter_(10),
    tolerance_(0.01)
    //invocations_(0),
    //nontrivial_(0),
    //nonconvergence_(0),
    //iterations_(0)
{}


/* Foam::deviceNutUSpaldingWallFunction::
deviceNutUSpaldingWallFunction
(
    const deviceNutUSpaldingWallFunction& patchField,
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const fvPatchFieldMapper& mapper
)
:
    deviceNutWallFunction
    (
        patchField,
        boundaryMeshPatch,
        internalField,
        mapper,
        mesh,
        mapper
    ),
    maxIter_(boundaryMeshPatch.maxIter_),
    tolerance_(boundaryMeshPatch.tolerance_)
    //invocations_(0),
    //nontrivial_(0),
    //nonconvergence_(0),
    //iterations_(0)
{} */


/* Foam::deviceNutUSpaldingWallFunction::
deviceNutUSpaldingWallFunction
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const dictionary& dict
)
:
    deviceNutWallFunction
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        dict
    ),
    maxIter_(dict.getOrDefault<label>("maxIter", 10)),
    tolerance_(dict.getOrDefault<scalar>("tolerance", 0.01))
    //invocations_(0),
    //nontrivial_(0),
    //nonconvergence_(0),
    //iterations_(0)
{} */


Foam::deviceNutUSpaldingWallFunction::
deviceNutUSpaldingWallFunction
(
    const deviceNutUSpaldingWallFunction& wfpsf
)
:
    deviceNutWallFunction(wfpsf),
    maxIter_(wfpsf.maxIter_),
    tolerance_(wfpsf.tolerance_)
    //invocations_(wfpsf.invocations_),
    //nontrivial_(wfpsf.nontrivial_),
    //nonconvergence_(wfpsf.nonconvergence_),
    //iterations_(wfpsf.iterations_)
{}


/* Foam::deviceNutUSpaldingWallFunction::
deviceNutUSpaldingWallFunction
(
    const deviceNutUSpaldingWallFunction& wfpsf,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh
)
:
    deviceNutWallFunction
    (
        wfpsf,
        internalField,
        mesh
    ),
    maxIter_(wfpsf.maxIter_),
    tolerance_(wfpsf.tolerance_)
    //invocations_(0),
    //nontrivial_(0),
    //nonconvergence_(0),
    //iterations_(0)
{} */


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::deviceNutUSpaldingWallFunction::
~deviceNutUSpaldingWallFunction()
{
    //if (debug)
    //{
    //    Info<< "deviceNutUSpaldingWallFunction :"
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

/* Foam::tmp<Foam::deviceField<Foam::scalar>>
Foam::deviceNutUSpaldingWallFunction::yPlus() const
{
    const label patchi = patch().index();

    const auto& turbModel = this->turbModel();
    // const auto& turbModel = db().lookupObject<turbulenceModel>
    // (
    //     IOobject::groupName
    //     (
    //         turbulenceModel::propertiesName,
    //         internalField().group()
    //     )
    // );

    const deviceField<scalar>& y = turbModel.y()[patchi];

    const devicePatchField<vector>& Uw = U(turbModel).boundaryField()[patchi];

    const tmp<deviceField<scalar>> tnuw = turbModel.nu()().boundaryField()[patchi];
    const deviceField<scalar>& nuw = tnuw();

    return y*calcUTau(mag(Uw.snGrad()))/nuw;
} */


/* void Foam::deviceNutUSpaldingWallFunction::write
(
    Ostream& os
) const
{
    deviceNutUSpaldingWallFunction::write(os);
    writeLocalEntries(os);
    fvPatchField<scalar>::writeValueEntry(os);
} */


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    /* makePatchTypeField
    (
        devicePatchField<scalar>,
        deviceNutUSpaldingWallFunction
    ); */
}


// ************************************************************************* //
