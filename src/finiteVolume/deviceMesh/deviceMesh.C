/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif
#include "deviceSurfaceField.H"
#include "deviceVolumeField.H"

// #include "fvCFD.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Constructor of the class
template <template<class> class deviceField>
Foam::deviceMesh<deviceField>::deviceMesh( fvMesh& mesh ):
    deviceSurfaceInterpolation<deviceField>(*this),
    mesh_(mesh),
    boundaryMesh_(mesh),
    nCells_(mesh.nCells()),
    nFaces_(mesh.nFaces()),
    nInternalFaces_(mesh.nInternalFaces()),
    nBoundaryFaces_(mesh.nFaces() - mesh.nInternalFaces()),
    owner_(mesh.nFaces(), const_cast<label*>( mesh.owner().cdata())),
    neighbour_(mesh.nInternalFaces(), const_cast<label*>(mesh.neighbour().cdata())),
#ifdef __CELLLOOPGRADIENT__
    ownerList_(mesh.nInternalFaces(), nullptr),
    ownerStart_((mesh.nCells() + 1), nullptr),
    neighList_(mesh.nInternalFaces(), nullptr),
    neighStart_((mesh.nCells() + 1), nullptr),
#endif
    V_(mesh.nCells(), const_cast<scalar*>(mesh.cellVolumes().cdata())),
    VPtr_(nullptr),
    C_(mesh.nCells(), const_cast<vector*>(mesh.cellCentres().cdata())),
    CPtr_(nullptr),
    magSf_(mesh.nFaces(), nullptr), // const_cast<scalar*>(mesh.magSf().cdata())),
    magSfPtr_(nullptr),
    Cf_(mesh.nFaces(), const_cast<vector*>(mesh.faceCentres().cdata())),
    CfPtr_(nullptr),
    Sf_(mesh.nFaces(), const_cast<vector*>(mesh.faceAreas().cdata())),
    SfPtr_(nullptr),
    cellCentreDist_(mesh.nInternalFaces(), nullptr),
    ownerFaceDist_(mesh.nFaces(), nullptr),
    neighFaceDist_(mesh.nInternalFaces(), nullptr)
{
/*----------------------------------------------------------------------------------------------------------------*\
        The reason calls to MemPool's template member functions requires the template keyword is given in
        ISO C++03 14.2/4:
            When the name of a member template specialization appears after . or -> in a postfix-expression,
            or after nested-name-specifier in a qualified-id, and the postfix-expression or qualified-id
            explicitly depends on a template-parameter (14.6.2), the member template name must be prefixed
            by the keyword template. Otherwise the name is assumed to name a non-template.
\*----------------------------------------------------------------------------------------------------------------*/

    // Compute distances used in the schemes
    computeDistancesAndFaceAreas();

    // Compute lists for cell loops
#if defined(__CELLLOOPGRADIENT__)
    computeCellLoopLists();
#endif

    return;
};

// Destructor of the class (clear memory)
template <template <class> class deviceField>
Foam::deviceMesh<deviceField>::~deviceMesh()
{

    return;
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

    // Make geometric data
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::makeV() const
{
    this->VPtr_ = new deviceField<scalar>(this->mesh_.nCells(), const_cast<scalar*>(this->mesh_.cellVolumes().cdata()));
    return;
}

template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::makeSf() const
{
    // Copying in the surface area vectors from OpenFOAM mesh
    this->SfPtr_ = new deviceSurfaceField<deviceField, vector>("Sf", *this);
    this->SfPtr_->copyIn(this->mesh_.Sf());
    return;
}

template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::makeMagSf() const
{
    this->magSfPtr_ = new deviceSurfaceField<deviceField, scalar>("magSf", *this);
    this->magSfPtr_->copyIn(this->mesh_.magSf());
    return;
}

template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::makeC() const
{
    this->CPtr_ = new deviceVolumeField<deviceField, vector>("Sf", *this);
    this->CPtr_->copyIn(this->mesh_.C());
    return;
}

template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::makeCf() const
{
    this->CfPtr_ = new deviceSurfaceField<deviceField, vector>("Sf", *this);
    this->CfPtr_->copyIn(this->mesh_.Cf());
    return;
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::deviceMesh<Foam::cudaField>;
#else
template class Foam::deviceMesh<Foam::cpuField>;
#endif

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// ************************************************************************* //
