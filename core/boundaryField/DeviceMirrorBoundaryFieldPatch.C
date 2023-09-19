/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 CINECA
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

#include "DeviceMirrorBoundaryFieldPatch.H"
#include "CPUMemoryPool.H"
#include "CUDAMemoryPool.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default constructor for the class
template <class MemPool, typename T>
Foam::DeviceMirrorBoundaryFieldPatch<MemPool, T>::DeviceMirrorBoundaryFieldPatch
(
    MemPool& pool
):
    pool_(pool),
    boundaryPatch_(nullptr),
    patchIdx_(0),
    fieldName_("uninitialized"),
    patchName_("uninitialized"),
    name_("uninitialized"),
    bcType_("unknown"),
    nComp_(0),
    boundaryValues_(nullptr)
{}

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <class MemPool, typename T>
Foam::DeviceMirrorBoundaryFieldPatch<MemPool, T>::DeviceMirrorBoundaryFieldPatch
(
          MemPool&                       pool,
    const DeviceMirrorBoundaryMeshPatch& boundaryPatch,
    const word&                          fieldName,
          label                          patchIdx,
    const word&                          type
):
    pool_(pool),
    boundaryPatch_(&boundaryPatch),
    patchIdx_(patchIdx),
    fieldName_(fieldName),
    patchName_("uninitialized"),
    name_("uninitialized"),
    bcType_(type),
    nComp_(0),
    boundaryValues_(nullptr)
{
    // Assign names
    this->patchName_ = this->boundaryPatch_->name();
    this->name_      = this->fieldName_ & " " & BCdata_n & " " & this->patchName_;
    /*
        // Check that the new boundary definition type is a type that contains no data
        assert( type != word::fixedValue );
        assert( type != word::fixedGradient );
    */
}

// Initialize a field boundary patch. This constructor assumes that the boundary condition does not need internal states.
template <class MemPool, typename T>
Foam::DeviceMirrorBoundaryFieldPatch<MemPool, T>::DeviceMirrorBoundaryFieldPatch
(
          MemPool&                       pool,
    const DeviceMirrorBoundaryMeshPatch* boundaryPatch,
          label                          patchIdx
):
    pool_(pool),
    boundaryPatch_(boundaryPatch),
    patchIdx_(patchIdx),
    fieldName_("uninitialized"),
    patchName_("uninitialized"),
    name_("uninitialized"),
    bcType_("unknown"),
    nComp_(0),
    boundaryValues_(nullptr)
{
    /*
        // Local variables
        err_k err;
        label bcType;
        // Read the boundary patch name
        assert( rdr->BCname( patchIdx, name_ ) == 0 );
        // Read the number of components
        assert( rdr->BCtype( patchIdx, &bcType ) == 0 );
        // Std::cout << "read bc type :: " << static_cast<label>(bcType) << std::endl;
        assert( bcType >= 0 );
        assert( bcType < static_cast<label>("unknown") );
        // Save the internal state for the boundary condition type
        bcType_ = static_cast<word>( bcType );
        // Read the number of components
        assert( rdr->BCndat( patchIdx, &nComp_ ) == 0 );
        if ( nComp_>0 )
        {
            // Configure the memory client
            assert( memInitArrays( 1 ) == 0 );
            assert( memAdd( BCdata_i, BCdata_n, nComp_*fsz ) == 0 );
        }
    */
}

// Default destructor for the class
template <class MemPool, typename T>
Foam::DeviceMirrorBoundaryFieldPatch<MemPool, T>::~DeviceMirrorBoundaryFieldPatch()
{
    /*
        name_           = "uninitialized";
        bcType_         = "unknown";
        nComp_          = 0;
        boundaryValues_ = nullptr;
    */
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::DeviceMirrorBoundaryFieldPatch<Foam::CPUMemoryPool, Foam::label>;
template class Foam::DeviceMirrorBoundaryFieldPatch<Foam::CPUMemoryPool, Foam::scalar>;
template class Foam::DeviceMirrorBoundaryFieldPatch<Foam::CPUMemoryPool, Foam::vector>;

template class Foam::DeviceMirrorBoundaryFieldPatch<Foam::CUDAMemoryPool, Foam::label>;
template class Foam::DeviceMirrorBoundaryFieldPatch<Foam::CUDAMemoryPool, Foam::scalar>;
template class Foam::DeviceMirrorBoundaryFieldPatch<Foam::CUDAMemoryPool, Foam::vector>;

// ************************************************************************* //