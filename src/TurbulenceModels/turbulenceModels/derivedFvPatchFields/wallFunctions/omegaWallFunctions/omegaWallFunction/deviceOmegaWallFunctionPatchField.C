/*---------------------------------------------------------------------------*\
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2022 OpenCFD Ltd.
    Copyright (C) 2023-2024 CINECA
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

#include "deviceOmegaWallFunctionPatchField.H"
#include "nutWallFunctionFvPatchScalarField.H"
#include "turbulenceModel.H"
#include "fvMatrix.H"
#include "addToRunTimeSelectionTable.H"
#include "deviceVolFieldsFwd.H"
#include "deviceGeometricField.H"
#include "deviceFvMatrix.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

Foam::scalar Foam::deviceOmegaWallFunctionPatchField::tolerance_ = 1e-5;

#ifdef have_cuda
Foam::deviceOmegaWallFunctionExecutor Foam::deviceOmegaWallFunctionPatchField::exec_ = cudaOmegaWallFunctionExecutor();
#else
Foam::deviceOmegaWallFunctionExecutor Foam::deviceOmegaWallFunctionPatchField::exec_ = cpuOmegaWallFunctionExecutor();
#endif

namespace Foam
{
    defineTypeNameAndDebug(deviceOmegaWallFunctionPatchField, 0);
}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::deviceOmegaWallFunctionPatchField::setMaster()
{
    if (master_ != -1)
    {
        return;
    }

    // WARNING: ASSUMING EMPTY GROUP
    const deviceturbulenceModel& turbModel = this->mesh().openFoamMesh().thisDb().lookupObject<deviceturbulenceModel>
    (
        IOobject::groupName
        (
            deviceturbulenceModel::propertiesName,
            ""
        )
    );

    const deviceVolScalarField& omega = turbModel.omega();

    const deviceBoundaryField<scalar, GeometricBoundaryField<scalar, fvPatchField, volMesh>>&
        bf = omega.boundaryField();

    label master = -1;
    // forAll(bf, patchi)
    for (label patchi=0; patchi<bf.numPatches(); ++patchi)
    {
        if (isA<deviceOmegaWallFunctionPatchField>(bf[patchi]))
        {
            deviceOmegaWallFunctionPatchField& opf = omegaPatch(patchi);

            if (master == -1)
            {
                master = patchi;
            }

            opf.master() = master;
        }
    }
}


void Foam::deviceOmegaWallFunctionPatchField::createAveragingWeights()
{
    // WARNING: ASSUMING EMPTY GROUP
    const deviceturbulenceModel& turbModel = this->mesh().openFoamMesh().thisDb().lookupObject<deviceturbulenceModel>
    (
        IOobject::groupName
        (
            deviceturbulenceModel::propertiesName,
            ""
        )
    );

    const deviceVolScalarField& omega = turbModel.omega();

    const deviceBoundaryField<scalar, GeometricBoundaryField<scalar, fvPatchField, volMesh>>&
        bf = omega.boundaryField();

    const deviceMesh& mesh = omega.mesh();

    if (initialised_) // && !mesh.changing()) // NOTA: da vedere come gestire eventuali mesh dinamiche
    {
        return;
    }

    deviceVolScalarField weights
    (
        "weights",
        mesh,
        0.0
    );
    // deviceField<scalar> weights(mesh.size(), Foam::Zero);

    DynamicList<label> omegaPatches(bf.numPatches());
    // forAll(bf, patchi)
    for (label patchi=0; patchi<bf.numPatches(); ++patchi)
    {
        if (isA<deviceOmegaWallFunctionPatchField>(bf[patchi]))
        {
            omegaPatches.append(patchi); //[patchi] = patchi;

            deviceOmegaWallFunctionPatchField& bfi = omegaPatch(patchi);

            const deviceField<label>& faceCells = bfi.faceCells();

            std::visit([&faceCells, &weights](const auto& exec)
                       {exec.weightsComputation(faceCells, weights.internalField());},
                       exec_);
        }
    }

    cornerWeights_.setSize(bf.numPatches());
    for (const auto& patchi : omegaPatches)
    {
        const devicePatchField& wf = weights.boundaryField()[patchi];
        cornerWeights_[patchi].resize_nocopy(wf.patchInternalField().ref().size());
        cornerWeights_[patchi] = wf.patchInternalField().ref();
        cornerWeights_[patchi].reciprocal();
        // cornerWeights_[patchi] = 1/wf.patchInternalField();
    }

    // G_.setSize(internalField().size(), 0.0);
    // omega_.setSize(internalField().size(), 0.0);

    initialised_ = true;
}



Foam::deviceOmegaWallFunctionPatchField&
Foam::deviceOmegaWallFunctionPatchField::omegaPatch
(
    const label patchi
)
{
    // const auto& omega =
    //     static_cast<const volScalarField&>(this->internalField());

    // WARNING: ASSUMING EMPTY GROUP
    const deviceturbulenceModel& turbModel = this->mesh().openFoamMesh().thisDb().lookupObject<deviceturbulenceModel>
    (
        IOobject::groupName
        (
            deviceturbulenceModel::propertiesName,
            ""
        )
    );
    const deviceVolScalarField& omega = turbModel.omega();

    // const volScalarField::Boundary& bf = omega.boundaryField();
    const deviceBoundaryField<scalar, GeometricBoundaryField<scalar, fvPatchField, volMesh>>&
        bf = omega.boundaryField();

    const auto& opf =
        refCast<const deviceOmegaWallFunctionPatchField>(bf[patchi]);

    return const_cast<deviceOmegaWallFunctionPatchField&>(opf);
}


void Foam::deviceOmegaWallFunctionPatchField::calculateTurbulenceFields
(
    const deviceturbulenceModel& turbModel,
    deviceField<scalar>& G0,
    deviceField<scalar>& omega0
)
{
    //- accumulate all of the G and omega contributions
    forAll(cornerWeights_, patchi)
    {
        if (cornerWeights_[patchi].size()) //!cornerWeights_[patchi].empty())
        {
            deviceOmegaWallFunctionPatchField& opf = omegaPatch(patchi);

            const deviceField<scalar>& w = cornerWeights_[patchi];

            opf.calculate(turbModel, w, opf, G0, omega0);
        }
    }

    //- apply zero-gradient condition for omega
    forAll(cornerWeights_, patchi)
    {
        if (cornerWeights_[patchi].size()) //!cornerWeights_[patchi].empty())
        {
            deviceOmegaWallFunctionPatchField& opf = omegaPatch(patchi);

            // opf == scalarField(omega0, opf.patch().faceCells());
            const deviceField<label>& faceCells = opf.faceCells();
            
            // for(label facei=0; facei<faceCells.size(); ++facei)
            // {
            //     opf[facei] = omega0[faceCells[facei]];
            // }
            std::visit([&faceCells, &omega0, &opf](const auto& exec){exec.applyZeroGradientCond(faceCells, omega0, opf);}, exec_);
        }
    }
}


void Foam::deviceOmegaWallFunctionPatchField::calculate
(
    const deviceturbulenceModel& turbModel,
    const deviceField<scalar>& cornerWeights,
    const deviceOmegaWallFunctionPatchField& patch, //devicePatch
    deviceField<scalar>& G0,
    deviceField<scalar>& omega0
)
{
    const label patchi = patch.patch().index();
    const deviceField<label>& faceCells = patch.faceCells();

    const tmp<deviceScalarField> tnutw = turbModel.nut(patchi);
    const deviceScalarField& nutw = tnutw();

    const deviceScalarField& y = turbModel.y()[patchi];

    const tmp<deviceScalarField> tnuw = turbModel.nu(patchi);
    const deviceScalarField& nuw = tnuw();

    const tmp<deviceVolScalarField> tk = turbModel.k();
    //const deviceVolScalarField& k = tk();
    const deviceField<scalar>& k = tk().internalField();

    const devicePatchField<vector>& Uw = turbModel.U().boundaryField()[patchi];

    const deviceScalarField magGradUw(mag(Uw.snGrad().ref()));

    const scalar Cmu25 = pow025(wallCoeffs_.Cmu());
    const scalar kappa = wallCoeffs_.kappa();
    const scalar yPlusLam = wallCoeffs_.yPlusLam();

    switch (blender_)
    {
        case blenderType::STEPWISE:
        {
            std::visit([this, &faceCells, &k, &nuw, &cornerWeights, &y, &omega0, Cmu25, kappa, yPlusLam]
                       (const auto& exec){exec.calculateOmegaStepWise(faceCells, k, nuw, cornerWeights, y, omega0,
                                                                    Cmu25, this->beta1_, kappa, yPlusLam);},
                        exec_);
            break;
        }

        case blenderType::BINOMIAL:
        {
            std::visit([this, &faceCells, &k, &nuw, &cornerWeights, &y, &omega0, Cmu25, kappa, yPlusLam]
                       (const auto& exec){exec.calculateOmegaBinomial(faceCells, k, nuw, cornerWeights, y, omega0,
                                                                Cmu25, this->beta1_, kappa, yPlusLam, this->n_);},
                        exec_);
            break;
        }

        case blenderType::MAX:
        {
            std::visit([this, &faceCells, &k, &nuw, &cornerWeights, &y, &omega0, Cmu25, kappa, yPlusLam]
                       (const auto& exec){exec.calculateOmegaMax(faceCells, k, nuw, cornerWeights, y, omega0,
                                                            Cmu25, this->beta1_, kappa, yPlusLam);},
                        exec_);
            break;
        }

        case blenderType::EXPONENTIAL:
        {
            std::visit([this, &faceCells, &k, &nuw, &cornerWeights, &y, &omega0, Cmu25, kappa, yPlusLam]
                       (const auto& exec){exec.calculateOmegaExponential(faceCells, k, nuw, cornerWeights, y, omega0,
                                                                    Cmu25, this->beta1_, kappa, yPlusLam);},
                        exec_);
            break;
        }

        case blenderType::TANH:
        {
            std::visit([this, &faceCells, &k, &nuw, &cornerWeights, &y, &omega0, Cmu25, kappa, yPlusLam]
                        (const auto& exec){exec.calculateOmegaTanh(faceCells, k, nuw, cornerWeights, y, omega0,
                                                            Cmu25, this->beta1_, kappa, yPlusLam);},
                        exec_);
            break;
        }
    }

    bool blenderNotStepWise = !(blender_ == blenderType::STEPWISE);

    std::visit([this, &faceCells, &k, &nuw, &nutw, &cornerWeights, &y, &magGradUw, &G0, Cmu25, kappa, yPlusLam, blenderNotStepWise]
               (const auto& exec){exec.calculateG(faceCells, k, nuw, nutw, cornerWeights, y, magGradUw, G0,
                                             Cmu25, this->beta1_, kappa, yPlusLam, blenderNotStepWise);},
               exec_);

    

    // Set omega and G
    /*forAll(nutw, facei)
    {
        const label celli = patch.faceCells()[facei];
        const scalar yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const scalar w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const scalar omegaVis = 6.0*nuw[facei]/(beta1_*sqr(y[facei]));

        // Contribution from the inertial sublayer
        const scalar omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        switch (blender_)
        {
            case blenderType::STEPWISE:
            {
                if (yPlus > yPlusLam)
                {
                    omega0[celli] += w*omegaLog;
                }
                else
                {
                    omega0[celli] += w*omegaVis;
                }
                break;
            }

            case blenderType::BINOMIAL:
            {
                omega0[celli] +=
                    w*pow
                    (
                        pow(omegaVis, n_) + pow(omegaLog, n_),
                        scalar(1)/n_
                    );
                break;
            }

            case blenderType::MAX:
            {
                // (PH:Eq. 27)
                omega0[celli] += max(omegaVis, omegaLog);
                break;
            }

            case blenderType::EXPONENTIAL:
            {
                // (PH:Eq. 31)
                const scalar Gamma = 0.01*pow4(yPlus)/(1 + 5*yPlus);
                const scalar invGamma = scalar(1)/(Gamma + ROOTVSMALL);

                omega0[celli] +=
                    w*(omegaVis*exp(-Gamma) + omegaLog*exp(-invGamma));
                break;
            }

            case blenderType::TANH:
            {
                // (KAS:Eqs. 33-34)
                const scalar phiTanh = tanh(pow4(0.1*yPlus));
                const scalar b1 = omegaVis + omegaLog;
                const scalar b2 =
                    pow(pow(omegaVis, 1.2) + pow(omegaLog, 1.2), 1.0/1.2);

                omega0[celli] += phiTanh*b1 + (1 - phiTanh)*b2;
                break;
            }
        }

        if (!(blender_ == blenderType::STEPWISE) || yPlus > yPlusLam)
        {
            G0[celli] +=
                w
               *(nutw[facei] + nuw[facei])
               *magGradUw[facei]
               *Cmu25*sqrt(k[celli])
               /(kappa*y[facei]);
        }
    }*/
}


/* ------ INIZIO COMMENTO ------

void Foam::omegaWallFunctionFvPatchScalarField::writeLocalEntries
(
    Ostream& os
) const
{
    wallFunctionBlenders::writeEntries(os);
    os.writeEntryIfDifferent<scalar>("beta1", 0.075, beta1_);
    wallCoeffs_.writeEntries(os);
}


------ FINE COMMENTO ------ */


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::deviceOmegaWallFunctionPatchField::deviceOmegaWallFunctionPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const scalar* srcData
)
:
    deviceFixedValuePatchField<scalar>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    ),
    wallFunctionBlenders(
        dictionary(mesh.openFoamMesh().time().path()+"/0/omega"),
        blenderType::BINOMIAL,
        scalar(2)
    ),
    faceCells_(boundaryMeshPatch.size(), &(mesh.owner().cdata()[boundaryMeshPatch.begin()])),
    initialised_(false),
    master_(-1),
    beta1_(0.075),
    wallCoeffs_(),
    G_(internalField.size(), 0.0),
    omega_(internalField.size(), 0.0),
    cornerWeights_()
{}


Foam::deviceOmegaWallFunctionPatchField::deviceOmegaWallFunctionPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const scalar value
)
:
    deviceFixedValuePatchField<scalar>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    ),
    wallFunctionBlenders(
        dictionary(mesh.openFoamMesh().time().path()+"/0/omega"),
        blenderType::BINOMIAL,
        scalar(2)
    ),
    faceCells_(boundaryMeshPatch.size(), &(mesh.owner().cdata()[boundaryMeshPatch.begin()])),
    initialised_(false),
    master_(-1),
    beta1_(0.075),
    wallCoeffs_(),
    G_(internalField.size(), 0.0),
    omega_(internalField.size(), 0.0),
    cornerWeights_()
{}


Foam::deviceOmegaWallFunctionPatchField::deviceOmegaWallFunctionPatchField
(
    const deviceOmegaWallFunctionPatchField& owfpsf
)
:
    deviceFixedValuePatchField<scalar>(owfpsf),
    wallFunctionBlenders(owfpsf),
    faceCells_(owfpsf.faceCells_),
    initialised_(owfpsf.initialised_),
    master_(-1),
    beta1_(owfpsf.beta1_),
    wallCoeffs_(owfpsf.wallCoeffs_),
    G_(owfpsf.internalField().size(), 0.0),
    omega_(owfpsf.internalField().size(), 0.0),
    cornerWeights_()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::deviceField<Foam::scalar>& Foam::deviceOmegaWallFunctionPatchField::G
(
    bool init
)
{
    if (patch().index() == master_)
    {
        if (init)
        {
            G_ = 0.0;
        }

        return G_;
    }

    return omegaPatch(master_).G();
}


Foam::deviceField<Foam::scalar>& Foam::deviceOmegaWallFunctionPatchField::omega
(
    bool init
)
{
    if (patch().index() == master_)
    {
        if (init)
        {
            omega_ = 0.0;
        }

        return omega_;
    }

    return omegaPatch(master_).omega(init);
}


void Foam::deviceOmegaWallFunctionPatchField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    setMaster();

    // WARNING: ASSUMING EMPTY GROUP
    const deviceturbulenceModel& turbModel = this->mesh().openFoamMesh().thisDb().lookupObject<deviceturbulenceModel>
    (
        IOobject::groupName
        (
            deviceturbulenceModel::propertiesName,
            ""
        )
    );

    if (patch().index() == master_)
    {
        createAveragingWeights();
        calculateTurbulenceFields(turbModel, G(true), omega(true));
    }

    const deviceField<scalar>& G0 = this->G();
    const deviceField<scalar>& omega0 = this->omega();

    // typedef DimensionedField<scalar, volMesh> FieldType;
    // FieldType& G = db().lookupObjectRef<FieldType>(turbModel.GName());
    // FieldType& omega = const_cast<FieldType&>(internalField());

    // deviceVolScalarField& Gdim = *turbModel.G().get(); //.ref();
    deviceField<scalar>& G = turbModel.G().constCast(); // Gdim.internalField();
    deviceField<scalar>& omega = const_cast<deviceField<scalar>&>(internalField());

    std::visit([this, &G0, &omega0, &G, &omega](const auto& exec)
               {exec.computeUpdateCoeffs(this->faceCells_, G0, omega0, G, omega);},
               exec_);
    /*forAll(*this, facei)
    {
        const label celli = faceCells_[facei];

        G[celli] = G0[celli];
        omega[celli] = omega0[celli];
    }*/

    devicePatchField<scalar>::updateCoeffs();
}


void Foam::deviceOmegaWallFunctionPatchField::updateWeightedCoeffs
(
    const deviceField<scalar>& weights
)
{
    if (updated())
    {
        return;
    }

    // WARNING: ASSUMING EMPTY GROUP
    const deviceturbulenceModel& turbModel = this->mesh().openFoamMesh().thisDb().lookupObject<deviceturbulenceModel>
    (
        IOobject::groupName
        (
            deviceturbulenceModel::propertiesName,
            ""
        )
    );

    setMaster();

    if (patch().index() == master_)
    {
        createAveragingWeights();
        calculateTurbulenceFields(turbModel, G(true), omega(true));
    }

    const deviceField<scalar>& G0 = this->G();
    const deviceField<scalar>& omega0 = this->omega();

    typedef DimensionedField<scalar, volMesh> FieldType;

    // FieldType& G = db().lookupObjectRef<FieldType>(turbModel.GName());
    // FieldType& omega = const_cast<FieldType&>(internalField());
    // scalarField& omegaf = *this;

    // deviceVolScalarField& Gdim = *turbModel.G().get(); //.ref();
    deviceField<scalar>& G = turbModel.G().ref(); // Gdim.internalField();
    deviceField<scalar>& omega = const_cast<deviceField<scalar>&>(internalField());
    deviceField<scalar>& omegaf = *this;

    // only set the values if the weights are > tolerance
    std::visit([this, &G0, &omega0, &weights, &G, &omega](const auto& exec)
               {exec.computeWeigthedUpdateCoeffs(this->tolerance_, this->faceCells_, G0, omega0, weights, G, omega, *this);},
               exec_);
    /*forAll(weights, facei)
    {
        const scalar w = weights[facei];

        if (w > tolerance_)
        {
            const label celli = patch().faceCells()[facei];

            G[celli] = (1.0 - w)*G[celli] + w*G0[celli];
            omega[celli] = (1.0 - w)*omega[celli] + w*omega0[celli];
            omegaf[facei] = omega[celli];
        }
    }*/

    devicePatchField<scalar>::updateCoeffs();
}


void Foam::deviceOmegaWallFunctionPatchField::manipulateMatrix
(
    deviceFvMatrix<scalar>& matrix
)
{
    if (manipulatedMatrix())
    {
        return;
    }

    matrix.setValues(faceCells(), patchInternalField());

    devicePatchField<scalar>::manipulateMatrix(matrix);
}


void Foam::deviceOmegaWallFunctionPatchField::manipulateMatrix
(
    deviceFvMatrix<scalar>& matrix,
    const deviceField<scalar>& weights
)
{
    if (manipulatedMatrix())
    {
        return;
    }

    // DynamicList<label> constraintCells(weights.size());
    // DynamicList<scalar> constraintValues(weights.size());  
    deviceField<label> constraintCells(weights.size());
    deviceField<scalar> constraintValues(weights.size());

    //  const labelUList& faceCells = patch().faceCells();

    // const DimensionedField<scalar, volMesh>& fld = internalField();
    const deviceField<scalar>& fld = internalField();

    label nConstarinedCells = 0;

    forAll(weights, facei)
    {
        // only set the values if the weights are > tolerance
        if (tolerance_ < weights[facei])
        {
            const label celli = faceCells_[facei];

            constraintCells[nConstarinedCells] =  celli;
            constraintValues[nConstarinedCells] = fld[celli];

            ++nConstarinedCells;
        }
    }
    
    constraintCells.resize_nocopy(nConstarinedCells);
    constraintValues.resize_nocopy(nConstarinedCells);

    if (debug)
    {
        Pout<< "Patch: " << patch().name()
            << ": number of constrained cells = " << constraintCells.size()
            << " out of " << patch().size()
            << endl;
    }

    matrix.setValues(constraintCells, constraintValues);

    devicePatchField<scalar>::manipulateMatrix(matrix);
}


/* ------ INIZIO COMMENTO ------

void Foam::omegaWallFunctionFvPatchScalarField::write
(
    Ostream& os
) const
{
    fvPatchField<scalar>::write(os);
    writeLocalEntries(os);
    fvPatchField<scalar>::writeValueEntry(os);
}

------ FINE COMMENTO ------ */


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// namespace Foam
// {
//     makePatchTypeField
//     (
//         fvPatchScalarField,
//         omegaWallFunctionFvPatchScalarField
//     );
// }


// ************************************************************************* //
