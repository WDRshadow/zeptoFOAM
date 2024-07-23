/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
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

Application
    fvmSuSpTest

Group
    unitTests

Description
    Unit test to verify mag implementation for deviceField class using
    gradients.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "simpleControl.H"
#include "fvOptions.H"

#include "zeptoFoamInit.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"
#include "deviceFvMatrix.H"
#include "deviceFvMatricesFwd.H"
#include "devicefvm.H"
#include "devicefvc.H"
#include "deviceCsrMatrix.H"
#include "deviceField.H"

#include "timer.H"
#include <cmath>

#ifdef have_cuda
#include <nvtx3/nvToolsExt.h>
#define pushProf(Name) nvtxRangePush(Name);
#define popProf nvtxRangePop();
#else
#define pushProf(Name)
#define popProf
#endif

#include "unitTestTools.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    bool verbose;
    bool amgxTest;
    checkVerbosity(argc, argv, verbose, amgxTest);

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    #include "createFields.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    uint64_t bytesRequired = std::min(131072 + 2048LLU*mesh.nCells(), 60129542144ULL);

    InfoIfVerbose << nl << "Creating timer" << nl << nl;
    timer timer_;
    scalar timeElapsed;

    InfoIfVerbose << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    MemoryPool* devPool = zeptoFoamCore.device_pool();

    InfoIfVerbose << "Copying mesh..." << nl << nl;
    deviceMesh devMesh(mesh);

    InfoIfVerbose << "Copying Temperature field..." << nl << nl;
    deviceVolScalarField devT("T", devMesh, T);

    InfoIfVerbose << "Copying Pressure field..." << nl << nl;
    deviceVolScalarField devp("p", devMesh, p);

    InfoIfVerbose << "Copying Velocity field..." << nl << nl;
    deviceVolVectorField devU("U", devMesh, U);

    InfoIfVerbose << "Copying Dynamic Viscosity field..." << nl << nl;
    deviceVolScalarField devnu("nu", devMesh, viscosity);

    InfoIfVerbose << "Copying phi field..." << nl << nl;
    deviceSurfaceScalarField devphi("phi", devMesh, phi);
    devU.boundaryField().setUpInletOutlet(devphi, pTraits<vector>::zero);

    InfoIfVerbose << "Computing T gradient..." << nl;
    tmp<volVectorField> gradT
    (
        fvc::grad<scalar>(T)
    );
    tmp<deviceVolVectorField> devGradT
    (
        devicefvc::grad<scalar>(devT)
    );


    // ------------------------------------------------------------------------
    // Additional values for testing

    // Single Type values
    const scalar c1 = 5.54093299;
    const vector c3 = {28.78429345,  27.77578641, -17.95102838};
    const dimensioned<scalar>& c1dp = dimensioned<scalar>(p.dimensions(), c1);
    const dimensioned<scalar>& c1dU = dimensioned<scalar>(U.dimensions(), c1);
    const dimensioned<vector>& c3dU = dimensioned<vector>(U.dimensions(), c3);

    // Host fields
    const DimensionedField<scalar, volMesh>& Td = T;
    const DimensionedField<vector, volMesh>& gradTd = gradT;
    const tmp<DimensionedField<scalar, volMesh>> tTd(T);
    const tmp<DimensionedField<vector, volMesh>> tgradTd(gradT);
    const tmp<volScalarField> tT(T);
    const tmp<volVectorField> tgradT(gradT);

    // Device Fields
    const deviceField<scalar>& devTi = devT.internalField();
    const deviceField<vector>& devGradTi = devGradT.cref().internalField();
    const tmp<deviceField<scalar>> tdevTi(devT.internalField());
    const tmp<deviceField<vector>> tdevGradTi(devGradT.cref().internalField());
    const tmp<deviceVolScalarField> tdevT(devT);
    const tmp<deviceVolVectorField> tdevGradT(devGradT.cref());

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


    // ------------------------------------------------------------------------
    // Test Su(scalar value, deviceVolScalarField) operator
    fvMatrix<scalar> Su_s_VolsFld
    (
        fvm::Su
        (
            c1dp,
            p
        )
    );
    deviceFvMatrix<scalar> devSu_s_VolsFld
    (
        devicefvm::Su
        (
            c1,
            devp
        )
    );
    InfoIfVerbose << "Test Su(scalar value, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(Su_s_VolsFld, devSu_s_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Sp(scalar value, deviceVolScalarField) operator
    fvMatrix<scalar> Sp_s_VolsFld
    (
        fvm::Sp
        (
            c1dp,
            p
        )
    );
    deviceFvMatrix<scalar> devSp_s_VolsFld
    (
        devicefvm::Sp
        (
            c1,
            devp
        )
    );
    InfoIfVerbose << "Test Sp(scalar value, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(Sp_s_VolsFld, devSp_s_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test SuSp(scalar value, deviceVolScalarField) operator
    fvMatrix<scalar> SuSp_s_VolsFld
    (
        fvm::SuSp
        (
            c1dp,
            p
        )
    );
    deviceFvMatrix<scalar> devSuSp_s_VolsFld
    (
        devicefvm::SuSp
        (
            c1,
            devp
        )
    );
    InfoIfVerbose << "Test SuSp(scalar value, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(SuSp_s_VolsFld, devSuSp_s_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Su(vector value, deviceVolVectorField) operator
    fvMatrix<vector> Su_v_VolvFld
    (
        fvm::Su
        (
            c3dU,
            U
        )
    );
    deviceFvMatrix<vector> devSu_v_VolvFld
    (
        devicefvm::Su
        (
            c3,
            devU
        )
    );
    InfoIfVerbose << "Test Su(vector value, deviceVolVectorField) operator:" << nl << nl;
    compareFvMatrices<vector>(Su_v_VolvFld, devSu_v_VolvFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Sp(vector value, deviceVolVectorField) operator
    fvMatrix<vector> Sp_s_VolvFld
    (
        fvm::Sp
        (
            c1dU,
            U
        )
    );
    deviceFvMatrix<vector> devSp_s_VolvFld
    (
        devicefvm::Sp
        (
            c1,
            devU
        )
    );
    InfoIfVerbose << "Test Sp(vector value, deviceVolVectorField) operator:" << nl << nl;
    compareFvMatrices<vector>(Sp_s_VolvFld, devSp_s_VolvFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test SuSp(vector value, deviceVolVectorField) operator
    fvMatrix<vector> SuSp_s_VolvFld
    (
        fvm::SuSp
        (
            c1dU,
            U
        )
    );
    deviceFvMatrix<vector> devSuSp_s_VolvFld
    (
        devicefvm::SuSp
        (
            c1,
            devU
        )
    );
    InfoIfVerbose << "Test SuSp(vector value, deviceVolVectorField) operator:" << nl << nl;
    compareFvMatrices<vector>(SuSp_s_VolvFld, devSuSp_s_VolvFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Su(scalar Field, deviceVolScalarField) operator
    fvMatrix<scalar> Su_sFld_VolsFld
    (
        fvm::Su
        (
            T,
            p
        )
    );
    deviceFvMatrix<scalar> devSu_sFld_VolsFld
    (
        devicefvm::Su
        (
            devTi,
            devp
        )
    );
    InfoIfVerbose << "Test Su(scalar Field, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(Su_sFld_VolsFld, devSu_sFld_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Sp(scalar Field, deviceVolScalarField) operator
    fvMatrix<scalar> Sp_sFld_VolsFld
    (
        fvm::Sp
        (
            T,
            p
        )
    );
    deviceFvMatrix<scalar> devSp_sFld_VolsFld
    (
        devicefvm::Sp
        (
            devTi,
            devp
        )
    );
    InfoIfVerbose << "Test Sp(scalar Field, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(Sp_sFld_VolsFld, devSp_sFld_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test SuSp(scalar Field, deviceVolScalarField) operator
    fvMatrix<scalar> SuSp_sFld_VolsFld
    (
        fvm::SuSp
        (
            T,
            p
        )
    );
    deviceFvMatrix<scalar> devSuSp_sFld_VolsFld
    (
        devicefvm::SuSp
        (
            devTi,
            devp
        )
    );
    InfoIfVerbose << "Test SuSp(scalar Field, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(SuSp_sFld_VolsFld, devSuSp_sFld_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Su(vector Field, deviceVolVectorField) operator
    fvMatrix<vector> Su_vFld_VolvFld
    (
        fvm::Su
        (
            gradT,
            U
        )
    );
    deviceFvMatrix<vector> devSu_vFld_VolvFld
    (
        devicefvm::Su
        (
            devGradTi,
            devU
        )
    );
    InfoIfVerbose << "Test Su(vector Field, deviceVolVectorField) operator:" << nl << nl;
    compareFvMatrices<vector>(Su_vFld_VolvFld, devSu_vFld_VolvFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Sp(vector Field, deviceVolVectorField) operator
    fvMatrix<vector> Sp_sFld_VolvFld
    (
        fvm::Sp
        (
            T,
            U
        )
    );
    deviceFvMatrix<vector> devSp_sFld_VolvFld
    (
        devicefvm::Sp
        (
            devTi,
            devU
        )
    );
    InfoIfVerbose << "Test Sp(vector Field, deviceVolVectorField) operator:" << nl << nl;
    compareFvMatrices<vector>(Sp_sFld_VolvFld, devSp_sFld_VolvFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test SuSp(vector Field, deviceVolVectorField) operator
    fvMatrix<vector> SuSp_sFld_VolvFld
    (
        fvm::SuSp
        (
            T,
            U
        )
    );
    deviceFvMatrix<vector> devSuSp_sFld_VolvFld
    (
        devicefvm::SuSp
        (
            devTi,
            devU
        )
    );
    InfoIfVerbose << "Test SuSp(vector Field, deviceVolVectorField) operator:" << nl << nl;
    compareFvMatrices<vector>(SuSp_sFld_VolvFld, devSuSp_sFld_VolvFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Su(scalar temp Field, deviceVolScalarField) operator
    fvMatrix<scalar> Su_tsFld_VolsFld
    (
        fvm::Su
        (
            tTd ,
            p
        )
    );
    deviceFvMatrix<scalar> devSu_tsFld_VolsFld
    (
        devicefvm::Su
        (
            tdevTi,
            devp
        )
    );
    InfoIfVerbose << "Test Su(scalar temp Field, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(Su_tsFld_VolsFld, devSu_tsFld_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Sp(scalar temp Field, deviceVolScalarField) operator
    fvMatrix<scalar> Sp_tsFld_VolsFld
    (
        fvm::Sp
        (
            tTd ,
            p
        )
    );
    deviceFvMatrix<scalar> devSp_tsFld_VolsFld
    (
        devicefvm::Sp
        (
            tdevTi,
            devp
        )
    );
    InfoIfVerbose << "Test Sp(scalar temp Field, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(Sp_tsFld_VolsFld, devSp_tsFld_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test SuSp(scalar temp Field, deviceVolScalarField) operator
    fvMatrix<scalar> SuSp_tsFld_VolsFld
    (
        fvm::SuSp
        (
            tTd ,
            p
        )
    );
    deviceFvMatrix<scalar> devSuSp_tsFld_VolsFld
    (
        devicefvm::SuSp
        (
            tdevTi,
            devp
        )
    );
    InfoIfVerbose << "Test SuSp(scalar temp Field, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(SuSp_tsFld_VolsFld, devSuSp_tsFld_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Su(vector temp Field, deviceVolVectorField) operator
    fvMatrix<vector> Su_tvFld_VolvFld
    (
        fvm::Su
        (
            tgradTd ,
            U
        )
    );
    deviceFvMatrix<vector> devSu_tvFld_VolvFld
    (
        devicefvm::Su
        (
            tdevGradTi,
            devU
        )
    );
    InfoIfVerbose << "Test Su(vector temp Field, deviceVolVectorField) operator:" << nl << nl;
    compareFvMatrices<vector>(Su_tvFld_VolvFld, devSu_tvFld_VolvFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Sp(vector temp Field, deviceVolVectorField) operator
    fvMatrix<vector> Sp_tsFld_VolvFld
    (
        fvm::Sp
        (
            tTd ,
            U
        )
    );
    deviceFvMatrix<vector> devSp_tsFld_VolvFld
    (
        devicefvm::Sp
        (
            tdevTi,
            devU
        )
    );
    InfoIfVerbose << "Test Sp(vector temp Field, deviceVolVectorField) operator:" << nl << nl;
    compareFvMatrices<vector>(Sp_tsFld_VolvFld, devSp_tsFld_VolvFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test SuSp(vector temp Field, deviceVolVectorField) operator
    fvMatrix<vector> SuSp_tsFld_VolvFld
    (
        fvm::SuSp
        (
            tTd ,
            U
        )
    );
    deviceFvMatrix<vector> devSuSp_tsFld_VolvFld
    (
        devicefvm::SuSp
        (
            tdevTi,
            devU
        )
    );
    InfoIfVerbose << "Test SuSp(vector temp Field, deviceVolVectorField) operator:" << nl << nl;
    compareFvMatrices<vector>(SuSp_tsFld_VolvFld, devSuSp_tsFld_VolvFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Su(scalar temp Geometric Field, deviceVolScalarField) operator
    fvMatrix<scalar> Su_tVolsFld_VolsFld
    (
        fvm::Su
        (
            tT,
            p
        )
    );
    deviceFvMatrix<scalar> devSu_tVolsFld_VolsFld
    (
        devicefvm::Su
        (
            tdevT,
            devp
        )
    );
    InfoIfVerbose << "Test Su(scalar temp Geometric Field, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(Su_tVolsFld_VolsFld, devSu_tVolsFld_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Sp(scalar temp Geometric Field, deviceVolScalarField) operator
    fvMatrix<scalar> Sp_tVolsFld_VolsFld
    (
        fvm::Sp
        (
            tT,
            p
        )
    );
    deviceFvMatrix<scalar> devSp_tVolsFld_VolsFld
    (
        devicefvm::Sp
        (
            tdevT,
            devp
        )
    );
    InfoIfVerbose << "Test Sp(scalar temp Geometric Field, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(Sp_tVolsFld_VolsFld, devSp_tVolsFld_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test SuSp(scalar temp Geometric Field, deviceVolScalarField) operator
    fvMatrix<scalar> SuSp_tVolsFld_VolsFld
    (
        fvm::SuSp
        (
            tT,
            p
        )
    );
    deviceFvMatrix<scalar> devSuSp_tVolsFld_VolsFld
    (
        devicefvm::SuSp
        (
            tdevT,
            devp
        )
    );
    InfoIfVerbose << "Test SuSp(scalar temp Geometric Field, deviceVolScalarField) operator:" << nl << nl;
    compareFvMatrices<scalar>(SuSp_tVolsFld_VolsFld, devSuSp_tVolsFld_VolsFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Su(vector temp Geometric Field, deviceVolVectorField) operator
    fvMatrix<vector> Su_tVolvFld_VolvFld
    (
        fvm::Su
        (
            tgradT,
            U
        )
    );
    deviceFvMatrix<vector> devSu_tVolvFld_VolvFld
    (
        devicefvm::Su
        (
            tdevGradT,
            devU
        )
    );
    InfoIfVerbose << "Test Su(vector temp Geometric Field, deviceVolVectorField) operator:" << nl << nl;
    compareFvMatrices<vector>(Su_tVolvFld_VolvFld, devSu_tVolvFld_VolvFld, verbose);
    InfoIfVerbose << nl;


    // ------------------------------------------------------------------------
    // Test Sp(vector temp Geometric Field, deviceVolVectorField) operator
    fvMatrix<vector> Sp_tVolsFld_VolvFld
    (
        fvm::Sp
        (
            tT,
            U
        )
    );
    deviceFvMatrix<vector> devSp_tVolsFld_VolvFld
    (
        devicefvm::Sp
        (
            tdevT,
            devU
        )
    );
    InfoIfVerbose << "Test Sp(vector temp Geometric Field, deviceVolVectorField) operator:" << nl << nl;
    compareFvMatrices<vector>(Sp_tVolsFld_VolvFld, devSp_tVolsFld_VolvFld, verbose);
    InfoIfVerbose << nl;


    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    InfoIfVerbose << nl;

    Info << "device Pool Max Occupancy: "; printf("%llu", devPool->maxOccupancy());
    Info << " / "; printf("%llu", devPool->size()); Info << " [bytes]" << nl << nl;

    InfoIfVerbose << "End\n" << endl;

    return 0;
}

// ************************************************************************* //
