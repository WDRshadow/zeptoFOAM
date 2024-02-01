/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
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

#include "deviceMesh.H"
#include "kernels.H"
#include "cpuField.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

// This function is used to update the values of the distances and face areas.
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::computeDistancesAndFaceAreas()
{
    const int* owners = owner_.cdata();
    const int* neighs = neighbour_.cdata();
    const double* CfPtr = reinterpret_cast<const double*>(Cf_.cdata());
    const double* CPtr = reinterpret_cast<const double*>(C_.cdata());
    const double* SfPtr = reinterpret_cast<const double*>(Sf_.cdata());
    double* cellCentreDistPtr = cellCentreDist_.data();
    double* ownerFaceDistPtr = ownerFaceDist_.data();
    double* neighFaceDistPtr = neighFaceDist_.data();
    double* magSfPtr = magSf_.data();

    // Computation
    for (int facei = 0; facei < nInternalFaces_; facei++)
    {
        // Extract indices
        int own = owners[facei];
        int nei = neighs[facei];

        // Compute distance along x direction
        double xofDist = CfPtr[3*facei  + 0] - CPtr[3*own + 0];
        double xnfDist = CfPtr[3*facei  + 0] - CPtr[3*nei + 0];
        double xccDist = CPtr[3*own + 0] - CPtr[3*nei + 0];

        // Compute distance along y direction
        double yofDist = CfPtr[3*facei  + 1] - CPtr[3*own + 1];
        double ynfDist = CfPtr[3*facei  + 1] - CPtr[3*nei + 1];
        double yccDist = CPtr[3*own + 1] - CPtr[3*nei + 1];

        // Compute distance along z direction
        double zofDist = CfPtr[3*facei  + 2] - CPtr[3*own + 2];
        double znfDist = CfPtr[3*facei  + 2] - CPtr[3*nei + 2];
        double zccDist = CPtr[3*own + 2] - CPtr[3*nei + 2];

        // Store the distances
        ownerFaceDistPtr[facei]  = sqrt(xofDist*xofDist + yofDist*yofDist + zofDist*zofDist);
        neighFaceDistPtr[facei]  = sqrt(xnfDist*xnfDist + ynfDist*ynfDist + znfDist*znfDist);
        cellCentreDistPtr[facei] = sqrt(xccDist*xccDist + yccDist*yccDist + zccDist*zccDist);
    // }
    // for (int facei = 0; facei < nInternalFaces_; facei++)
    // {
        magSfPtr[facei] = sqrt(SfPtr[3*facei + 0]*SfPtr[3*facei + 0] +
                               SfPtr[3*facei + 1]*SfPtr[3*facei + 1] +
                               SfPtr[3*facei + 2]*SfPtr[3*facei + 2]);
    }

    for (int patchId = 0; patchId < boundaryMesh_.size(); patchId++)
    {
        const int beginFace = boundaryMesh_[patchId].begin();
        const int endFace = boundaryMesh_[patchId].end();
        for (int facei = beginFace; facei <= endFace; facei++)
        {
            // Extract indices
            int own = owners[facei];

            // Compute distance component by component
            double xofDist = CfPtr[3*facei  + 0] - CPtr[3*own + 0];
            double yofDist = CfPtr[3*facei  + 1] - CPtr[3*own + 1];
            double zofDist = CfPtr[3*facei  + 2] - CPtr[3*own + 2];

            magSfPtr[facei] = sqrt(SfPtr[3*facei + 0]*SfPtr[3*facei + 0] +
                                   SfPtr[3*facei + 1]*SfPtr[3*facei + 1] +
                                   SfPtr[3*facei + 2]*SfPtr[3*facei + 2]);

            double magSfCoeff = 1.0 / magSfPtr[facei];

            double nx = SfPtr[3*facei  + 0]*magSfCoeff;
            double ny = SfPtr[3*facei  + 1]*magSfCoeff;
            double nz = SfPtr[3*facei  + 2]*magSfCoeff;

            // Store the distances
            ownerFaceDistPtr[facei]  = xofDist*nx + yofDist*ny + zofDist*nz;

        }
        deviceSynchronize();
    }
    return;
};

// This function computes lists for cell loops.
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::computeCellLoopLists()
{
#ifdef __CELLLOOPGRADIENT__
    /* kernels::ComputeCellLoopLists
    (
        nCells_,
        nInternalFaces_,
        owner_,
        neighbour_,
        ownerList_,
        neighList_
    );
    kernels::LDUSYSComputeCellLoopStarts
    (
        nCells_,
        nInternalFaces_,
        owner_,
        neighbour_,
        ownerList_,
        neighList_,
        ownerStart_,
        neighStart_
    ); */
#endif
    return;
};

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::deviceMesh<Foam::cpuField>::computeDistancesAndFaceAreas();
template void Foam::deviceMesh<Foam::cpuField>::computeCellLoopLists();

// ************************************************************************* //
