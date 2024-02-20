/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

Application
    geoFieldCopy

Group
    unitTests

Description
    Unit test to check copyIn and copyOut functions for device geometric
    fields.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "simpleControl.H"
#include "fvOptions.H"

#include "zeptoFoamInit.H"
#include "deviceMesh.H"
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
#include "deviceFvMatrix.H"
#include "deviceFvMatricesFwd.H"
#include "devicefvm.H"
#include "devicefvc.H"
#include "deviceCsrMatrix.H"

#include "timer.H"
#include "kernels.H"
#include <cmath>
#include "linear.H"

#include "unitTestTools.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    bool verbose = checkVerbosity(argc, argv);
    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"


    #include "createFields.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    uint64 bytesRequired = 1024 * mesh.nCells();

    InfoIfVerbose << "Creating timer" << nl << nl;
    timer timer_;
    scalar timeElapsed;

    InfoIfVerbose << "Creating device memory pool" << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    deviceMemoryPool* devPool = zeptoFoamCore.device_pool();

    InfoIfVerbose << "Copying mesh..." << nl;
    deviceMesh<deviceField> devMesh(mesh);

    scalar* temp;
    scalar fldError, hstL2Norm, devL2Norm;
    label offset;

    InfoIfVerbose << nl << "// --------------------------------------------------------" << nl;
    InfoIfVerbose << "Test copying scalar volume field:" << nl << nl;

    // --------------------------------------------------------
    // Initializing test FOAM volume field
    InfoIfVerbose << "Initializing T" << endl;
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        T[celli] = scalar(celli) / mesh.nCells();
    }
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            T.boundaryFieldRef()[patchi].data()[facei] = scalar(facei) / T.boundaryField()[patchi].size() + patchi + 1;
        }
    }

    // --------------------------------------------------------
    // Copying test FOAM volume field into device volume field
    deviceVolumeField<deviceField, scalar>devT("devT", devMesh);
    devT.copyIn(T);
    InfoIfVerbose << endl << "Content copied from T to devT. " << nl << nl;

    // --------------------------------------------------------
    // Checking result
    temp = new scalar[mesh.nCells()];
    devT.internalField().copyOut(temp);
    fldError  = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking copied internal field" << nl;
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        fldError  += std::abs(T[celli] - temp[celli]);
        hstL2Norm += std::abs(T[celli]);
        devL2Norm += std::abs(temp[celli]);
    }
    printfIfVerbose("\t\tOpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\t  device field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error    (L1 Norm): %23.16e\n", fldError);
    Info << "\tFOAM to device volume field copy test (internal): "
         << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        fldError  = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking copied patch " << patchi << " field" << nl;
        delete [] temp;
        temp = new scalar[T.boundaryField()[patchi].size()];
        devT.boundaryField()[patchi].copyOut(temp);
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            fldError  += std::abs(T.boundaryField()[patchi][facei] - temp[facei]);
            hstL2Norm += std::abs(T.boundaryField()[patchi][facei]);
            devL2Norm += std::abs(temp[facei]);
        }
        printfIfVerbose("\t\tOpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\t  device field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error    (L1 Norm): %23.16e\n", fldError);
        Info << "\tFOAM to device volume field copy test (patch " << patchi << "): "
             << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    }
    delete [] temp;

    // --------------------------------------------------------
    // Copying device volume field to continuous array
    label N = mesh.nCells();
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
        N+=T.boundaryField()[patchi].size();
    scalar* TPtr = new scalar[N];
    devT.copyOut(TPtr);
    InfoIfVerbose << endl << "Content copied from devT to TPtr." << nl << nl;

    // --------------------------------------------------------
    // Checking result
    fldError  = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking copied internal field" << nl;
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        fldError  += std::abs(T[celli] - TPtr[celli]);
        hstL2Norm += std::abs(T[celli]);
        devL2Norm += std::abs(TPtr[celli]);
    }
    printfIfVerbose("\t\tOpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\t   array field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error    (L1 Norm): %23.16e\n", fldError);
    Info << "\tDevice to array volume field copy test (internal): "
         << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    offset = mesh.nCells();
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        fldError  = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking copied patch " << patchi << " field" << nl;
        devT.boundaryField()[patchi].copyOut(temp);
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            fldError  += std::abs(T.boundaryField()[patchi][facei] - TPtr[facei+offset]);
            hstL2Norm += std::abs(T.boundaryField()[patchi][facei]);
            devL2Norm += std::abs(TPtr[facei+offset]);
        }
        printfIfVerbose("\t\tOpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\t   array field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error    (L1 Norm): %23.16e\n", fldError);
        Info << "\tDevice to array volume field copy test (patch " << patchi << "): "
             << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
        offset += T.boundaryField()[patchi].size();
    }

    // --------------------------------------------------------
    // Re-initializing test array volume field
    InfoIfVerbose << endl << "Re-initializing TPtr" << endl;
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        TPtr[celli] = T.boundaryField().size() + scalar(mesh.nCells() - celli - 1) / mesh.nCells();
    }
    offset = mesh.nCells();
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            TPtr[facei+offset] = T.boundaryField().size() - patchi - 1 + scalar(T.boundaryField()[patchi].size() - facei - 1) / T.boundaryField()[patchi].size();
        }
        offset += T.boundaryField()[patchi].size();
    }

    // --------------------------------------------------------
    // Copying from array to device volume field
    devT.copyIn(TPtr);
    InfoIfVerbose << endl << "Content copied from TPtr to devT. " << nl << nl;

    // --------------------------------------------------------
    // Checking result
    fldError  = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking copied internal field" << nl;
    temp = new scalar[mesh.nCells()];
    devT.internalField().copyOut(temp);
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        fldError  += std::abs(temp[celli] - TPtr[celli]);
        hstL2Norm += std::abs(TPtr[celli]);
        devL2Norm += std::abs(temp[celli]);
    }
    offset = mesh.nCells();
    printfIfVerbose("\t\t array field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\tdevice field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error  (L1 Norm): %23.16e\n", fldError);
    Info << "\tArray to device volume field copy test (internal): "
         << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        fldError  = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking copied patch " << patchi << " field" << nl;
        delete [] temp;
        temp = new scalar[T.boundaryField()[patchi].size()];
        devT.boundaryField()[patchi].copyOut(temp);
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            fldError  += std::abs(temp[facei] - TPtr[facei+offset]);
            hstL2Norm += std::abs(TPtr[facei+offset]);
            devL2Norm += std::abs(temp[facei]);
        }
        offset += T.boundaryField()[patchi].size();
        printfIfVerbose("\t\t array field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\tdevice field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error  (L1 Norm): %23.16e\n", fldError);
        Info << "\tArray to device volume field copy test (patch " << patchi << "): "
             << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    }
    delete [] temp;

    // --------------------------------------------------------
    // Copying from device volume field back to FOAM
    devT.copyOut(T);
    InfoIfVerbose << endl << "Content copied from devT to T." << nl << nl;

    // --------------------------------------------------------
    // Checking result
    fldError  = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking copied internal field" << nl;
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        fldError  += std::abs(TPtr[celli] - T[celli]);
        hstL2Norm += std::abs(TPtr[celli]);
        devL2Norm += std::abs(T[celli]);
    }
    offset = mesh.nCells();
    printfIfVerbose("\t\t   array field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\tOpenFOAM field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error    (L1 Norm): %23.16e\n", fldError);
    Info << "\tDevice to FOAM volume field copy test (internal): "
         << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        fldError  = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking copied patch " << patchi << " field" << nl;
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            fldError  += std::abs(TPtr[facei+offset] - T.boundaryField()[patchi][facei]);
            hstL2Norm += std::abs(TPtr[facei+offset]);
            devL2Norm += std::abs(T.boundaryField()[patchi][facei]);
        }
        offset += T.boundaryField()[patchi].size();
        printfIfVerbose("\t\t    array field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\ttOpenFOAM field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error     (L1 Norm): %23.16e\n", fldError);
        Info << "\tDevice to FOAM volume field copy test (patch " << patchi << "): "
             << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    }
    delete [] TPtr;

    InfoIfVerbose << nl << "// --------------------------------------------------------" << nl;
    InfoIfVerbose << "Test copying scalar surface field:" << nl << nl;

    // --------------------------------------------------------
    // Creating test FOAM surface field
    linear<scalar> lin(mesh);
    tmp<surfaceScalarField> Tftmp = lin.interpolate(T);
    surfaceScalarField& Tf = Tftmp.ref();

    // --------------------------------------------------------
    // Initializing test FOAM surface field
    InfoIfVerbose << "Initializing Tf" << endl;
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        Tf[facei] = scalar(facei) / mesh.nInternalFaces();
    }
    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
    {
        for (label facei = 0; facei < Tf.boundaryField()[patchi].size(); ++facei)
        {
            Tf.boundaryFieldRef()[patchi].data()[facei] = scalar(facei) / Tf.boundaryField()[patchi].size() + patchi + 1;
        }
    }

    // --------------------------------------------------------
    // Copying test FOAM surface field into device volume field
    deviceSurfaceField<deviceField, scalar>devTf("devTf", devMesh);
    devTf.copyIn(Tf);
    InfoIfVerbose << endl << "Content copied from Tf to devTf. " << nl << nl;

    // --------------------------------------------------------
    // Checking result
    temp = new scalar[mesh.nInternalFaces()];
    devTf.internalField().copyOut(temp);
    fldError  = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking copied internal field" << nl;
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        fldError  += std::abs(Tf[facei] - temp[facei]);
        hstL2Norm += std::abs(Tf[facei]);
        devL2Norm += std::abs(temp[facei]);
    }
    printfIfVerbose("\t\tOpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\t  device field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error    (L1 Norm): %23.16e\n", fldError);
    Info << "\tFOAM to device surface field copy test (internal): "
         << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
    {
        fldError  = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking copied patch " << patchi << " field" << nl;
        delete [] temp;
        temp = new scalar[Tf.boundaryField()[patchi].size()];
        devTf.boundaryField()[patchi].copyOut(temp);
        for (label facei = 0; facei < Tf.boundaryField()[patchi].size(); ++facei)
        {
            fldError  += std::abs(Tf.boundaryField()[patchi][facei] - temp[facei]);
            hstL2Norm += std::abs(Tf.boundaryField()[patchi][facei]);
            devL2Norm += std::abs(temp[facei]);
        }
        printfIfVerbose("\t\tOpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\t  device field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error    (L1 Norm): %23.16e\n", fldError);
        Info << "\tFOAM to device surface field copy test (patch " << patchi << "): "
             << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    }
    delete [] temp;

    // --------------------------------------------------------
    // Copying device surface field to continuous array
    N = mesh.nInternalFaces();
    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
        N+=Tf.boundaryField()[patchi].size();
    scalar* TfPtr = new scalar[N];
    devTf.copyOut(TfPtr);
    InfoIfVerbose << endl << "Content copied from devTf to TfPtr." << nl << nl;

    // --------------------------------------------------------
    // Checking result
    fldError  = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking copied internal field" << nl;
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        fldError  += std::abs(Tf[facei] - TfPtr[facei]);
        hstL2Norm += std::abs(Tf[facei]);
        devL2Norm += std::abs(TfPtr[facei]);
    }
    printfIfVerbose("\t\tOpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\t   array field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error    (L1 Norm): %23.16e\n", fldError);
    Info << "\tDevice to array surface field copy test (internal): "
         << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    offset = mesh.nInternalFaces();
    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
    {
        fldError  = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking copied patch " << patchi << " field" << nl;
        devT.boundaryField()[patchi].copyOut(temp);
        for (label facei = 0; facei < Tf.boundaryField()[patchi].size(); ++facei)
        {
            fldError  += std::abs(Tf.boundaryField()[patchi][facei] - TfPtr[facei+offset]);
            hstL2Norm += std::abs(Tf.boundaryField()[patchi][facei]);
            devL2Norm += std::abs(TfPtr[facei+offset]);
        }
        printfIfVerbose("\t\tOpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\t   array field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error    (L1 Norm): %23.16e\n", fldError);
        Info << "\tDevice to array surface field copy test (patch " << patchi << "): "
             << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
        offset += Tf.boundaryField()[patchi].size();
    }

    // --------------------------------------------------------
    // Re-initializing test array surface field
    InfoIfVerbose << endl << "Re-initializing TfPtr" << endl;
    // [...]

    // --------------------------------------------------------
    // Copying from array to device surface field
    devTf.copyIn(TfPtr);
    InfoIfVerbose << endl << "Content copied from TfPtr to devTf. " << nl << nl;

    // --------------------------------------------------------
    // Checking result
    fldError  = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking copied internal field" << nl;
    temp = new scalar[mesh.nInternalFaces()];
    devTf.internalField().copyOut(temp);
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        fldError  += std::abs(temp[facei] - TfPtr[facei]);
        hstL2Norm += std::abs(TfPtr[facei]);
        devL2Norm += std::abs(temp[facei]);
    }
    offset = mesh.nInternalFaces();
    printfIfVerbose("\t\t array field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\tdevice field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error  (L1 Norm): %23.16e\n", fldError);
    Info << "\tArray to device surface field copy test (internal): "
         << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        fldError  = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking copied patch " << patchi << " field" << nl;
        delete [] temp;
        temp = new scalar[T.boundaryField()[patchi].size()];
        devTf.boundaryField()[patchi].copyOut(temp);
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            fldError  += std::abs(temp[facei] - TfPtr[facei+offset]);
            hstL2Norm += std::abs(TfPtr[facei+offset]);
            devL2Norm += std::abs(temp[facei]);
        }
        offset += T.boundaryField()[patchi].size();
        printfIfVerbose("\t\t array field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\tdevice field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error  (L1 Norm): %23.16e\n", fldError);
        Info << "\tArray to device surface field copy test (patch " << patchi << "): "
             << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    }
    delete [] temp;

    // --------------------------------------------------------
    // Copying from device surface field back to FOAM
    devTf.copyOut(Tf);
    InfoIfVerbose << endl << "Content copied from devTf to Tf." << nl << nl;

    // --------------------------------------------------------
    // Checking result
    fldError  = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking copied internal field" << nl;
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        fldError  += std::abs(TfPtr[facei] - Tf[facei]);
        hstL2Norm += std::abs(TfPtr[facei]);
        devL2Norm += std::abs(Tf[facei]);
    }
    offset = mesh.nInternalFaces();
    printfIfVerbose("\t\t   array field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\tOpenFOAM field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error    (L1 Norm): %23.16e\n", fldError);
    Info << "\tDevice to FOAM surface field copy test (internal): "
         << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
    {
        fldError  = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking copied patch " << patchi << " field" << nl;
        for (label facei = 0; facei < Tf.boundaryField()[patchi].size(); ++facei)
        {
            fldError  += std::abs(TfPtr[facei+offset] - Tf.boundaryField()[patchi][facei]);
            hstL2Norm += std::abs(TfPtr[facei+offset]);
            devL2Norm += std::abs(Tf.boundaryField()[patchi][facei]);
        }
        offset += Tf.boundaryField()[patchi].size();
        printfIfVerbose("\t\t    array field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\ttOpenFOAM field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error     (L1 Norm): %23.16e\n", fldError);
        Info << "\tDevice to FOAM surface field copy test (patch " << patchi << "): "
             << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    }
    delete [] TfPtr;

    InfoIfVerbose << endl << "device Pool Max Occupancy: " << static_cast<label>(devPool->maxOccupancy())
          << " / " << static_cast<label>(devPool->size()) << " [bytes]" << nl << nl;
    InfoIfVerbose << "End\n" << endl;

    return 0;
}

// ************************************************************************* //
