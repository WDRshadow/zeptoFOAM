/*---------------------------------------------------------------------------*\
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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
    faceColoring

Group
    grpMesh

Description
    Create data structures usefull to run loops on cell faces on GPU.

Usage


\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "timeSelector.H"
#include "Time.H"
#include "fvMesh.H"
#include "globalMeshData.H"
#include "vtkCoordSetWriter.H"
#include "vtkSurfaceWriter.H"
#include "IOdictionary.H"
#include "regionProperties.H"
#include "polyMeshTools.H"

#include "fvCFD.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "addCheckCaseOptions.H"
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const cellList& cells = mesh.cells();

    //- Computation of full mesh cellFaces
    /*const label nCells = cells.size();

    labelIOList cellFacesStart
    (
        IOobject
        (
            "cellFacesStart",
            runTime.constant(),
            mesh.meshSubDir,
            runTime,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        nCells + 1
    );

    label totNfaces = 0;
    cellFacesStart[0] = 0;

    for(label i=0; i<nCells; ++i)
    {
        totNfaces += cells[i].nFaces();
        cellFacesStart[i+1] = totNfaces;
    }

    labelIOList cellFaces
    (
        IOobject
        (
            "cellFaces",
            runTime.constant(),
            mesh.meshSubDir,
            runTime,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        totNfaces
    );

    label faceIterator = 0;
    forAll(cells, celli)
    {
        for (const label facei : cells[celli])
        {
            // cellFaces[faceIterator] = facei;

            ++faceIterator;

            if(faceIterator > totNfaces)
            {
                Pout << "_!_ faceIterator > totNfaces" << nl;
                break;
            }
        }
    }

    cellFaces.write(true);
    cellFacesStart.write(true);

    Pout << "Mesh quantities written" << nl;*/

    //- Computation of patch cellFaces and coloring
    const fvBoundaryMesh& boundary = mesh.boundary();
    const label nPatches = boundary.size();

    IOList<labelList> cellFacesPatch
    (
        IOobject
        (
            "cellFacesPatch",
            runTime.constant(),
            mesh.meshSubDir,
            runTime,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        nPatches
    );

    IOList<labelList> cellFacesStartPatch
    (
        IOobject
        (
            "cellFacesStartPatch",
            runTime.constant(),
            mesh.meshSubDir,
            runTime,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        nPatches
    );

    IOList<labelList> faceColoring
    (
        IOobject
        (
            "faceColoring",
            runTime.constant(),
            mesh.meshSubDir,
            runTime,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        nPatches
    );

    Info << "Computing patch faceColoring ..." << nl;

    forAll(boundary, patchi)
    {
        // Pout << "Computing patchi[" << patchi << "]" << " of type: " << boundary[patchi].type() <<
        //     " and size = " << boundary[patchi].size() << nl;

        const labelUList& faceCells = boundary[patchi].faceCells();

        cellFacesStartPatch[patchi].resize(faceCells.size()+1);

        label patchTotNfaces = 0;
        cellFacesStartPatch[patchi][0] = 0;

        for(label i=0; i<faceCells.size(); ++i)
        {
            patchTotNfaces += cells[faceCells[i]].nFaces();
            cellFacesStartPatch[patchi][i+1] = patchTotNfaces;
        }
        cellFacesPatch[patchi].resize(patchTotNfaces);
        faceColoring[patchi].resize(patchTotNfaces);

        label faceIterator = 0;

        forAll(faceCells, patchCelli)
        {
            const label celli = faceCells[patchCelli];

            for(const label facei : cells[celli])
            {
                // cellFacesPatch[patchi].append(facei);
                cellFacesPatch[patchi][faceIterator] = facei;

                label position = -1;
                for(label j=0; j<faceIterator; ++j)
                {
                    if(cellFacesPatch[patchi][j] == facei)
                    {
                        position = j;
                        break;
                    }
                }

                if(position != -1)
                {
                    faceColoring[patchi][faceIterator] = faceColoring[patchi][position];
                    // faceColoring[patchi].append(faceColoring[patchi][position]);
                }
                else
                {
                    faceColoring[patchi][faceIterator] = patchCelli;
                    // faceColoring[patchi].append(patchCelli);
                }

                ++faceIterator;
            }
        }

    }

    Info << nl << "Patch computation completed" << nl;

    faceColoring.write(true);
    cellFacesPatch.write(true);
    cellFacesStartPatch.write(true);

    return 0;
}


// ************************************************************************* //
