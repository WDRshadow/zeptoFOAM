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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"


    #include "createFields.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    uint64 bytesRequired = 1024 * mesh.nCells();

    Info << "Creating timer" << nl << nl;
    timer timer_;
    scalar timeElapsed;

    Info << "Creating device memory pool" << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    deviceMemoryPool* devPool = zeptoFoamCore.device_pool();

    Info << "Copying mesh..." << nl;
    deviceMesh<deviceField> devMesh(mesh);

    Info << "Copying Temperature field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devT("T", devMesh, T);

    Info << "Altering T's content. " << endl;
    scalar tot = 0;
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        T[celli] = 0.000004;
        tot += T[celli];
    }
    Info << "\tInternal field content: " << tot << endl;
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        tot = 0;
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            T.boundaryFieldRef()[patchi].data()[facei] = 0.0002;
            tot += T.boundaryFieldRef()[patchi].data()[facei];
        }
        Info << "\tPatch " << patchi << " content: " << tot << endl;
    }

    deviceVolumeField<deviceField, scalar>devT2("devT", devMesh);
    devT2.copyIn(T);

    scalar* temp = new scalar[mesh.nCells()];
    devT2.internalField().copyOut(temp);
    Info << endl << "Content copied from T to devT2. " << endl;
    tot = 0;
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        tot += temp[celli];
    }
    Info << "\tInternal field content: " << tot << endl;
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        tot = 0;
        delete [] temp;
        temp = new scalar[T.boundaryField()[patchi].size()];
        devT2.boundaryField()[patchi].copyOut(temp);
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            tot += temp[facei];
        }
        Info << "\tPatch " << patchi << " content: " << tot << endl;
    }
    delete [] temp;


    label N = mesh.nCells();
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
        N+=T.boundaryField()[patchi].size();
    scalar* TPtr = new scalar[N];
    devT2.copyOut(TPtr);

    Info << endl << "Altering the array's content. " << endl;
    tot = 0;
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        TPtr[celli] -= 0.000002;
        tot += TPtr[celli];
    }
    Info << "\tInternal field content: " << tot << endl;
    label offset = mesh.nCells();
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        tot = 0;
        // Info << "\tOffset: " << offset << endl;
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            TPtr[facei+offset] -= 0.0001;
            tot += TPtr[facei+offset];
        }
        offset += T.boundaryField()[patchi].size();
        Info << "\tPatch " << patchi << " content: " << tot << endl;
    }

    devT2.copyIn(TPtr);

    temp = new scalar[mesh.nCells()];
    devT2.internalField().copyOut(temp);
    Info << endl << "Content copied from array to devT2. " << endl;
    tot = 0;
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        tot += temp[celli];
    }
    Info << "\tInternal field content: " << tot << endl;
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        tot = 0;
        delete [] temp;
        temp = new scalar[T.boundaryField()[patchi].size()];
        devT2.boundaryField()[patchi].copyOut(temp);
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            tot += temp[facei];
        }
        Info << "\tPatch " << patchi << " content: " << tot << endl;
    }
    delete [] temp;

    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            T.boundaryFieldRef()[patchi].data()[facei] = 0.0;
        }
    }

    devT2.copyOut(T);

    Info << endl << "Content copied back to T. " << endl;
    tot = 0;
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        tot += T[celli];
    }
    Info << "\tInternal field content: " << tot << endl;
    for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
    {
        tot = 0;
        for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
        {
            tot += T.boundaryFieldRef()[patchi].data()[facei];
        }
        Info << "\tPatch " << patchi << " content: " << tot << endl;
    }
    delete [] TPtr;

    linear<scalar> lin(mesh);
    tmp<surfaceScalarField> Tftmp = lin.interpolate(T);
    surfaceScalarField& Tf = Tftmp.ref();

    Info << "Setting Tf's content. " << endl;
    tot = 0;
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        Tf[facei] = 0.000007;
        tot += Tf[facei];
    }
    Info << "\tInternal field content: " << tot << endl;
    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
    {
        tot = 0;
        for (label facei = 0; facei < Tf.boundaryField()[patchi].size(); ++facei)
        {
            Tf.boundaryFieldRef()[patchi].data()[facei] = 0.0003;
            tot += Tf.boundaryFieldRef()[patchi].data()[facei];
        }
        Info << "\tPatch " << patchi << " content: " << tot << endl;
    }

    deviceSurfaceField<deviceField, scalar>devTf("devTf", devMesh);
    devTf.copyIn(Tf);

    temp = new scalar[mesh.nInternalFaces()];
    devTf.internalField().copyOut(temp);
    Info << endl << "Content copied from Tf to devTf. " << endl;
    tot = 0;
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        tot += temp[facei];
    }
    Info << "\tInternal field content: " << tot << endl;
    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
    {
        tot = 0;
        delete [] temp;
        temp = new scalar[Tf.boundaryField()[patchi].size()];
        devTf.boundaryField()[patchi].copyOut(temp);
        for (label facei = 0; facei < Tf.boundaryField()[patchi].size(); ++facei)
        {
            tot += temp[facei];
        }
        Info << "\tPatch " << patchi << " content: " << tot << endl;
    }
    delete [] temp;


    N = mesh.nInternalFaces();
    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
        N+=Tf.boundaryField()[patchi].size();
    scalar* TfPtr = new scalar[N];
    devTf.copyOut(TfPtr);

    Info << endl << "Altering the array's content. " << endl;
    tot = 0;
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        TfPtr[facei] -= 0.0000035;
        tot += TfPtr[facei];
    }
    Info << "\tInternal field content: " << tot << endl;
    offset = mesh.nInternalFaces();
    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
    {
        tot = 0;
        // Info << "\tOffset: " << offset << endl;
        for (label facei = 0; facei < Tf.boundaryField()[patchi].size(); ++facei)
        {
            TfPtr[facei+offset] -= 0.00015;
            tot += TfPtr[facei+offset];
        }
        offset += Tf.boundaryField()[patchi].size();
        Info << "\tPatch " << patchi << " content: " << tot << endl;
    }

    devTf.copyIn(TfPtr);

    temp = new scalar[mesh.nInternalFaces()];
    devTf.internalField().copyOut(temp);
    Info << endl << "Content copied from array to devTf. " << endl;
    tot = 0;
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        tot += temp[facei];
    }
    Info << "\tInternal field content: " << tot << endl;
    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
    {
        tot = 0;
        delete [] temp;
        temp = new scalar[Tf.boundaryField()[patchi].size()];
        devTf.boundaryField()[patchi].copyOut(temp);
        for (label facei = 0; facei < Tf.boundaryField()[patchi].size(); ++facei)
        {
            tot += temp[facei];
        }
        Info << "\tPatch " << patchi << " content: " << tot << endl;
    }
    delete [] temp;

    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
    {
        for (label facei = 0; facei < Tf.boundaryField()[patchi].size(); ++facei)
        {
            Tf.boundaryFieldRef()[patchi].data()[facei] = 0.0;
        }
    }

    devTf.copyOut(Tf);

    Info << endl << "Content copied back to Tf. " << endl;
    tot = 0;
    for (label facei = 0; facei < mesh.nInternalFaces(); ++facei)
    {
        tot += Tf[facei];
    }
    Info << "\tInternal field content: " << tot << endl;
    for (label patchi = 0; patchi < Tf.boundaryField().size(); ++patchi)
    {
        tot = 0;
        for (label facei = 0; facei < Tf.boundaryField()[patchi].size(); ++facei)
        {
            tot += Tf.boundaryFieldRef()[patchi].data()[facei];
        }
        Info << "\tPatch " << patchi << " content: " << tot << endl;
    }

    delete [] TfPtr;
    Info << endl << "device Pool Max Occupancy: " << static_cast<label>(devPool->maxOccupancy())
          << " / " << static_cast<label>(devPool->size()) << " [bytes]" << nl << nl;
    Info << "End\n" << endl;

    return 0;
}

// ************************************************************************* //
