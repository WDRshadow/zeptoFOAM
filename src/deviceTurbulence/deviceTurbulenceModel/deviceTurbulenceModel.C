/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

#include "deviceTurbulenceModel.H"
#include "deviceFvMatrix.H"
#include "deviceWALE.H"
#include "tmp.H"
#include "deviceNutUSpaldingWallFunction.H"
#include "nearWallDist.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
Foam::deviceTurbulenceModel::deviceTurbulenceModel
(
    const incompressible::turbulenceModel& foamModel,
    const deviceVolVectorField& devU,
    volScalarField& nutFoam
):
    U_(devU),
    nut_(deviceVolScalarField("nut", devU.mesh(), nutFoam)),
    nu_(deviceVolScalarField("nu", devU.mesh(), 0.0)),
    y_(devU.mesh().boundaryMesh().size())
{
    // Set up nutUSpalding Wall Function manually - UGLY
    for (label patchi = 0; patchi < nut_.boundaryField().numPatches(); ++patchi)
    {
        if (nut_.boundaryField()[patchi].type() == "nutUSpaldingWallFunction" ||
            nut_.boundaryField()[patchi].type() == "nutWallFunction")
        {
            devicePatchField<scalar>& pFld = nut_.boundaryField()[patchi];
            deviceNutUSpaldingWallFunction& pFldUSWF = *reinterpret_cast<deviceNutUSpaldingWallFunction*>(&pFld);
            pFldUSWF.turbModelPtr() = this;
        }
    }
    Info << "Copying nu field..." << nl << nl;
    volScalarField nu(foamModel.nu()());
    nu_ = deviceVolScalarField("nu", devU.mesh(), nu);
    nearWallDist yFoam = nearWallDist(devU.mesh().openFoamMesh());
    for(int patchi=0; patchi<devU.mesh().boundaryMesh().size(); ++patchi)
    {
        y_[patchi] = tmp<deviceField<scalar>>::New(yFoam[patchi].size(), yFoam[patchi].cdata());
    }
}

//- Validate the turbulence fields after construction
//  Update derived fields as required
void Foam::deviceTurbulenceModel::validate()
{}

// Generic patch field constructor
#define newtmpTurbModel(modelType, foamModel, devU)   \
    autoPtr<deviceTurbulenceModel> tmpfield           \
        (                                             \
            new modelType                             \
            (                                         \
                foamModel,                            \
                devU                                  \
            )                                         \
        );                                            \
    return tmpfield;

// Static constructor method with data source
Foam::autoPtr<Foam::deviceTurbulenceModel>
Foam::deviceTurbulenceModel::New
(
    const word& modelType,
    const incompressible::turbulenceModel& foamModel,
    const deviceVolVectorField& devU,
    volScalarField& nutFoam
)
{
    return autoPtr<deviceTurbulenceModel>(new deviceWALE(foamModel,devU,nutFoam));
    //if (modelType == "WALE")
    //{
    //    newtmpTurbModel(deviceWALE, foamModel, devU)
    //}
    //else
    //{
    //    FatalErrorInFunction << "ERROR: " << modelType <<
    //    " boundary condition is not implemented" << abort(FatalError);
    //    newtmpTurbModel(deviceWALE, foamModel, devU)
    //}
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

void Foam::deviceTurbulenceModel::correct
(
)
{

}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //
// ************************************************************************* //
