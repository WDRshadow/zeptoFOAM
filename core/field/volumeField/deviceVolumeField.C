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

#include "deviceVolumeField.H"
#include "cpuMemoryPool.H"
#include "cudaMemoryPool.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default constructor (providing geometric field)
template <class MemPool, typename T>
Foam::deviceVolumeField<MemPool, T>::deviceVolumeField
(
    const word& fieldName,
    deviceMesh<MemPool>& mesh,
    GeometricField<T, fvPatchField, volMesh>& volumeField //,
    // fldBnd_t* fbp
):
    Foam::deviceGeometricField<MemPool>::deviceGeometricField( fieldName, mesh ), // fldBnd_t* fbp );
    srcCellData_(nullptr),
    // srcBdryData_(nullptr),
    cellValues_(nullptr),
    bdryValues_(nullptr),
    nComp_(0),
    cellValuesSize_(0),
    bdryValuesSize_(0),
    cellValuesName_(""),
    bdryValuesName_("")
{
    // Compute the needed dimensions
    this->cellValuesSize_ = (label) this->mesh_.nCells();
    this->bdryValuesSize_ = (label) this->mesh_.nBoundaryFaces();
    this->nComp_ = sizeof(T) / sizeof(scalar);

    // Assign field names
    this->cellValuesName_ = this->fieldName() & " " & cellValues_n;
    this->bdryValuesName_ = this->fieldName() & " " & bdryValues_n;

    // Push cCentres_ to memory pool:
    this->srcCellData_ =  (T*) volumeField.data();
    this->cellValues_ = MemPool::getInstance()->template push<T>(this->cellValuesName_, this->cellValuesSize_, this->srcCellData_);
    // this->srcBdryData_ =  (T*) volumeField.???;
    // this->bdryValues_ = MemPool::getInstance()->template push<T>(this->bdryValuesName_, this->bdryValuesSize_, this->srcBdryData_);
};

// Default constructor (providing pointer to data)
template <class MemPool, typename T>
Foam::deviceVolumeField<MemPool, T>::deviceVolumeField
(
    const word& fieldName,
    deviceMesh<MemPool>& mesh,
    T* volumeField //,
    // fldBnd_t* fbp
):
    Foam::deviceGeometricField<MemPool>::deviceGeometricField( fieldName, mesh ), // fldBnd_t* fbp );
    srcCellData_(nullptr),
    // srcBdryData_(nullptr),
    cellValues_(nullptr),
    bdryValues_(nullptr),
    nComp_(0),
    cellValuesSize_(0),
    bdryValuesSize_(0),
    cellValuesName_(""),
    bdryValuesName_("")
{
    // Compute the needed dimensions
    this->cellValuesSize_ = (label) this->mesh_.nCells();
    this->bdryValuesSize_ = (label) this->mesh_.nBoundaryFaces();
    this->nComp_ = sizeof(T) / sizeof(scalar);

    // Assign field names
    this->cellValuesName_ = this->fieldName() & " " & cellValues_n;
    this->bdryValuesName_ = this->fieldName() & " " & bdryValues_n;

    // Push cCentres_ to memory pool:
    this->srcCellData_ = volumeField;
    this->cellValues_ = MemPool::getInstance()->template push<T>(this->cellValuesName_, this->cellValuesSize_, this->srcCellData_);
    // this->srcBdryData_ = ???;
    // this->bdryValues_ = MemPool::getInstance()->template push<T>(this->bdryValuesName_, this->bdryValuesSize_, this->srcBdryData_);

};

// Default constructor (initialized with no assigned values)
template <class MemPool, typename T>
Foam::deviceVolumeField<MemPool, T>::deviceVolumeField
(
    const word& fieldName,
    deviceMesh<MemPool>& mesh //,
    // fldBnd_t* fbp
):
    Foam::deviceGeometricField<MemPool>::deviceGeometricField( fieldName, mesh ), // fldBnd_t* fbp );
    srcCellData_(nullptr),
    // srcBdryData_(nullptr),
    cellValues_(nullptr),
    bdryValues_(nullptr),
    nComp_(0),
    cellValuesSize_(0),
    bdryValuesSize_(0),
    cellValuesName_(""),
    bdryValuesName_("")
{
    // Compute the needed dimensions
    this->cellValuesSize_ = (label) this->mesh_.nCells();
    this->bdryValuesSize_ = (label) this->mesh_.nBoundaryFaces();
    this->nComp_ = sizeof(T) / sizeof(scalar);

    // Assign field names
    this->cellValuesName_ = this->fieldName() & " " & cellValues_n;
    this->bdryValuesName_ = this->fieldName() & " " & bdryValues_n;

    // Push cCentres_ to memory pool:
    this->cellValues_ = MemPool::getInstance()->template push<T>(this->cellValuesName_, this->cellValuesSize_, nullptr);
    // this->bdryValues_ = MemPool::getInstance()->template push<T>(this->bdryValuesName_, this->bdryValuesSize_, nullptr);

};

// constructor (initialized with a constant value)
template <class MemPool, typename T>
Foam::deviceVolumeField<MemPool, T>::deviceVolumeField
(
    const word& fieldName,
    deviceMesh<MemPool>& mesh,
    T& value
):
    Foam::deviceGeometricField<MemPool>::deviceGeometricField( fieldName, mesh ),
    srcCellData_(nullptr),
    // srcBdryData_(nullptr),
    cellValues_(nullptr),
    bdryValues_(nullptr),
    nComp_(0),
    cellValuesSize_(0),
    bdryValuesSize_(0),
    cellValuesName_(""),
    bdryValuesName_("")
{
    // Compute the needed dimensions
    this->cellValuesSize_ = (label) this->mesh_.nCells();
    this->bdryValuesSize_ = (label) this->mesh_.nBoundaryFaces();
    this->nComp_ = sizeof(T) / sizeof(scalar);

    // Assign field names
    this->cellValuesName_ = this->fieldName() & " " & cellValues_n;
    this->bdryValuesName_ = this->fieldName() & " " & bdryValues_n;

    // Push cellValues to memory pool:
    this->cellValues_ = MemPool::getInstance()->template push<T>(this->cellValuesName_, this->cellValuesSize_, nullptr);
    MemPool::getInstance()->template memSet<T>(this->cellValuesName_, value);
#ifndef have_cuda
    Info << this->cellValues_[15] << " " << this->cellValues_[21] << nl;
#endif
    // this->bdryValues_ = MemPool::getInstance()->template push<T>(this->bdryValuesName_, this->bdryValuesSize_, nullptr);
};

// Destructor of the class (clear memory)
template <class MemPool, typename T>
Foam::deviceVolumeField<MemPool, T>::~deviceVolumeField()
{

}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Copies source data into memory pool (cell values)
template <class MemPool, typename T>
void Foam::deviceVolumeField<MemPool, T>::cellValuesCopyIn(uint64 nElements, uint64 offset)
{
    if (this->srcCellData_ != nullptr)
        MemPool::getInstance()->template copyIn<T>(this->cellValuesName_, this->srcCellData_, nElements, offset);
    else Info << "ERROR: no source data pointer for \"" << this->cellValuesName_ << "\" volume field." << nl;
    return;
};

// Copies source data into memory pool (boundary values)
template <class MemPool, typename T>
void Foam::deviceVolumeField<MemPool, T>::bdryValuesCopyIn(uint64 nElements, uint64 offset)
{
    // if (this->srcBdryData_ != nullptr)
    //     MemPool::getInstance()->template copyIn<T>(this->bdryValuesName_, this->srcBdryData_, nElements, offset);
    // else Info << "ERROR: no source data pointer for \"" << this->bdryValuesName_ << "\" volume field." << nl;
    return;
};

// Copies memory pool data back into source (cell values)
template <class MemPool, typename T>
void Foam::deviceVolumeField<MemPool, T>::cellValuesCopyOut(uint64 nElements, uint64 offset)
{
    if (this->srcCellData_ != nullptr)
        MemPool::getInstance()->template copyOut<T>(this->cellValuesName_, this->srcCellData_, nElements, offset);
    else Info << "ERROR: no source data pointer for \"" << this->cellValuesName_ << "\" volume field." << nl;
    return;
};

// Copies memory pool data back into source (boundary values)
template <class MemPool, typename T>
void Foam::deviceVolumeField<MemPool, T>::bdryValuesCopyOut(uint64 nElements, uint64 offset)
{
    // if (this->srcBdryData_ != nullptr)
    //     MemPool::getInstance()->template copyOut<T>(this->bdryValuesName_, this->srcBdryData_, nElements, offset);
    // else Info << "ERROR: no source data pointer for \"" << this->bdryValuesName_ << "\" volume field." << nl;
    return;
};

// Set a reference value for the field. This routine works for scalar fields or for vector field but the refValue is the same for all the components.
template <class MemPool, typename T>
void Foam::deviceVolumeField<MemPool, T>::setRefValue( label refCell, scalar refValue )
{
  /*
  // Local variables
  const label& cell_lo        = 0;
  const label& cell_hi        = mesh_->nCells()-1;
  const label& bdry_lo        = 0;
  const label& bdry_hi        = mesh_->nBoundaryFaces()-1;
  const label& nComp          = nComp_;
  const label& nInternalFaces = mesh_->nInternalFaces();
  const label& cellStride     = mesh_->nCells();
  const label& bdryStride     = mesh_->nBoundaryFaces();
        scalar* cellValues     = this->cellValues();
        scalar* bdryValues     = this->bdryValues();
  // Computation of boundary cells
  // BUG-FIX
  // -------
  // N.B. It is necessary to call the kernel for the boundary values
  // before the kernel for the internal values, otherwise the offset
  // will be modified
  m_kernels[cpu_KERNELS]->VolFldBdrySetRefValue
  (
    bdry_lo,        // Start index for the cell values
    bdry_hi,        // End Index for the cell values
    nComp,          // Number of components
    nInternalFaces, // Number of internal faces
    cellStride,     // Stride used to save cell data
    bdryStride,     // Stride used to save boundary values
    refCell,        // Index of the reference cell
    refValue,       // Value to be enforced
    cellValues,     // Cell values
    bdryValues      // Boundary values
  );
  // Computation of internal cells
  m_kernels[cpu_KERNELS]->VolFldCellSetRefValue
  (
    cell_lo,    // Start index for the cell values
    cell_hi,    // End Index for the cell values
    nComp,      // Number of components
    cellStride, // Stride used to save cell data
    refCell,    // Index of the reference cell
    refValue,   // Value to be enforced
    cellValues  // Cell values
  );
  */
  return;
};

// Function used to update the pointer to the definition of the boundary condition to be applied to the field and then apply them.
template <class MemPool, typename T>
void Foam::deviceVolumeField<MemPool, T>::UpdateBoundaryValues( void ) // fldBnd_t* fbp )
{
    /*
    // Local variables
    label pid;
    // Apply the correct kernel to impose the boundary conditions
    for ( pid=0; pid<(*fbp).nPatches(); ++pid )
    {
      switch ( (*fbp)[pid].type() )
      {
        // FIXED VALUE BOUNDARY CONDITIONS ----------------------------------
        case bcType_e::fixedValue:
        {
          // Local variables
          const label& lo                = ((*fbp)[pid].geom()).lo();
          const label& hi                = ((*fbp)[pid].geom()).hi();
          const label& nComp             = nComp_;
          const label& nInternalFaces    = mesh_->nInternalFaces();
          const label& bdryStride        = mesh_->nBoundaryFaces();
          const label* owners            = mesh_->ownersId();
          const scalar* bcInitValues      = (*fbp)[pid].bcValues();
                scalar* boundaryValues    = this->bdryValues();
          // Call fixed value kernel
          m_kernels[cpu_KERNELS]->VolFldBndSetBoundaryValuesFixedValue
          (
            lo,
            hi,
            nComp,
            nInternalFaces,
            bdryStride,
            owners,
            bcInitValues,
            boundaryValues
          );
          // Exit switch;
          break;
        };
        // FIXED GRADIENT BOUNDARY CONDITIONS -------------------------------
        case bcType_e::fixedGradient:
        {
          // Local variables
          const label& lo                = ((*fbp)[pid].geom()).lo();
          const label& hi                = ((*fbp)[pid].geom()).hi();
          const label& nComp             = nComp_;
          const label& nInternalFaces    = mesh_->nInternalFaces();
          const label& cellStride        = mesh_->nCells();
          const label& bdryStride        = mesh_->nBoundaryFaces();
          const label* owners            = mesh_->ownersId();
          const grd_k* ofDist            = mesh_->OFdist();
          const scalar* cellValues        = this->cellValues();
          const scalar* bcInitValues      = (*fbp)[pid].bcValues();
                scalar* boundaryValues    = this->bdryValues();
          // Call fixed gradient kernel
          m_kernels[cpu_KERNELS]->VolFldBndSetBoundaryValuesFixedGradient
          (
            lo,
            hi,
            nComp,
            nInternalFaces,
            cellStride,
            bdryStride,
            owners,
            ofDist,
            cellValues,
            bcInitValues,
            boundaryValues
          );
          break;
        };
        // EMPTY BOUNDARY CONDITIONS ----------------------------------------
        case bcType_e::empty:
        {
          // Local variables
          const label& lo                = ((*fbp)[pid].geom()).lo();
          const label& hi                = ((*fbp)[pid].geom()).hi();
          const label& nComp             = nComp_;
          const label& nInternalFaces    = mesh_->nInternalFaces();
          const label& cellStride        = mesh_->nCells();
          const label& bdryStride        = mesh_->nBoundaryFaces();
          const label* owners            = mesh_->ownersId();
          const scalar* cellValues        = this->cellValues();
                scalar* boundaryValues    = this->bdryValues();
          // Call empty kernel
          m_kernels[cpu_KERNELS]->VolFldBndSetBoundaryValuesEmpty
          (
            lo,
            hi,
            nComp,
            nInternalFaces,
            cellStride,
            bdryStride,
            owners,
            cellValues,
            boundaryValues
          );
          break;
        };
        // DO NOTHING BOUNDARY CONDITIONS -----------------------------------
        case bcType_e::calculated:
        {
          // Just do nothing
          __debug_printf__( "Just do nothing BC...\n" );
          break;
        }
        default:
        {
          std::cout << "FOUND a NO-OP BOUNDARY CONDITION!!!!" << std::endl;
          assert( false );
        };
      };
    };
    */
    return;
};

// Reset to zero the field and the boundary patches
template <class MemPool, typename T>
void Foam::deviceVolumeField<MemPool, T>::reset()
{
    /*
    // Local variables
    const label& cell_lo        = 0;
    const label& cell_hi        = mesh_->nCells()-1;
    const label& bdry_lo        = mesh_->nInternalFaces();
    const label& bdry_hi        = mesh_->nFaces_minusOne();
    const label& nComp          = nComp_;
    const label& nInternalFaces = mesh_->nInternalFaces();
    const label& cellStride     = mesh_->nCells();
    const label& bdryStride     = mesh_->nBoundaryFaces();
          scalar* cellValues     = this->cellValues();
          scalar* bdryValues     = this->bdryValues();

    // Computation
    m_kernels[cpu_KERNELS]->VolFldCellSetToZero
    (
      cell_lo,    // Start index for the cell values
      cell_hi,    // End index for the cell values
      nComp,      // Number of components in the field
      cellStride, // Cell stride used to save the cell data
      cellValues  // Cell values of the field
    );
    m_kernels[cpu_KERNELS]->VolFldBdrySetToZero
    (
      bdry_lo,        // Start index for the boundary values
      bdry_hi,        // End index for the boundary values
      nComp,          // Number of components in the field
      nInternalFaces, // Number of internal faces in the field
      bdryStride,     // Boundary stride used to save the boundary data
      bdryValues      // Boundary values of the field
    );
    */
    return;
};


// Initialize the internal field (target) with the gradient of the input (source) field.
template <class MemPool, typename T>
Foam::deviceVolumeField<MemPool, T>& Foam::deviceVolumeField<MemPool, T>::initGrad( Foam::deviceVolumeField<MemPool, Foam::scalar>& arg) // , fldBnd_t* fbp )
{
    /*
    // Local variables
    const label& face_lo             = 0;
    const label& face_hi             = mesh_->nInternalFaces_minusOne();
    const label& bdry_lo             = mesh_->nInternalFaces();
    const label& bdry_hi             = mesh_->nFaces_minusOne();
    const label& nCompSource         = arg.nComponents();
    const label& nCompTarget         = nComp_;
    const label& nInternalFaces      = mesh_->nInternalFaces();
    const label& cellStride          = mesh_->nCells();
    const label& bdryStride          = mesh_->nBoundaryFaces();
    const label& faceStride          = mesh_->faceStride();
    const label* owners              = mesh_->ownersId();
    const label* neighs              = mesh_->neighsId();
    const grd_k* FareaVec            = mesh_->FareaVec();
    const grd_k* interp              = mesh_->interp();
    const scalar* cellValuesSource    = arg.cellValues();
    const scalar* bdryValuesSource    = arg.bdryValues();
          scalar* cellValuesTarget    = this->cellValues();
          scalar* bdryValuesTarget    = this->bdryValues();
          // scalar* faceValuesTemp      = (scalar*) mesh_->tempFlux();
    // Additional lists for cell loop gradient computation
  #ifdef __CELLLOOPGRADIENT__
    const label& cell_lo             = 0;
    const label& cell_hi             = mesh_->nCells();
    const label* ownerList           = mesh_->ownerList();
    const label* neighList           = mesh_->neighList();
    const label* ownerStart          = mesh_->ownerStart();
    const label* neighStart          = mesh_->neighStart();
  #endif
    // Set internal cells to zero
    m_kernels[cpu_KERNELS]->VolFldCellSetToZero
    (
      face_lo,          // Start index for the cell values
      face_hi,          // End Index for the cell values
      nComp_,          // Number of components
      cellStride,       // Stride used for the cell values
      cellValuesTarget  // Cell values
    );
    // Set boundary cells to zero
    m_kernels[cpu_KERNELS]->VolFldBdrySetToZero
    (
      bdry_lo,          // Start index for the cell values
      bdry_hi,          // End Index for the cell values
      nComp_,          // Number of components
      nInternalFaces,   // Number of internal faces
      bdryStride,       // Stride used for the cell values
      bdryValuesTarget  // Cell values
    );
    // Compute the gradient for the internal cells
  #ifndef __CELLLOOPGRADIENT__
    m_kernels[cpu_KERNELS]->VolFldComputeGradientInternalCells
    (
      face_lo,          // Start index for the cell values
      face_hi,          // End Index for the cell values
      nInternalFaces,   // Number of internal faces
      nCompSource,      // Number of components of the source field
      nCompTarget,      // Number of components of the target field
      cellStride,       // Cell stride used to save the cell data
      faceStride,       // Cell stride used to save the cell data
      owners,           // Owners of each face
      neighs,           // Neighbours of each face
      interp,           // Interpolation coefficients
      FareaVec,         // Faces area vectors
      cellValuesSource, // Cell values of the source field
      // faceValuesTemp,   // Temporary face buffer for storing fluxes
      cellValuesTarget  // Cell values of the target field
    );
  #endif
  #ifdef __CELLLOOPGRADIENT__
    m_kernels[cpu_KERNELS]->VolFldComputeGradientInternalCells_CellLoop
    (
      cell_lo,          // Start index for the cell values
      cell_hi,          // End Index for the cell values
      face_lo,          // Start index for the cell values
      face_hi,          // End Index for the cell values
      nInternalFaces,   // Number of internal faces
      nCompSource,      // Number of components of the source field
      nCompTarget,      // Number of components of the target field
      cellStride,       // Cell stride used to save the cell data
      faceStride,       // Cell stride used to save the cell data
      owners,           // Owners of each face
      neighs,           // Neighbours of each face
      ownerList,        // Owners of each face
      neighList,        // Neighbours of each face
      ownerStart,       // Owners of each face
      neighStart,       // Neighbours of each face
      interp,           // Interpolation coefficients
      FareaVec,         // Faces area vectors
      cellValuesSource, // Cell values of the source field
      // faceValuesTemp,   // Temporary face buffer for storing fluxes
      cellValuesTarget  // Cell values of the target field
    );
  #endif
    m_kernels[cpu_KERNELS]->VolFldComputeGradientBoundaryCells
    (
      bdry_lo,          // Start index for the cell values
      bdry_hi,          // End Index for the cell values
      nInternalFaces,   // Number of internal faces
      nCompSource,      // Number of components of the source field
      nCompTarget,      // Number of components of the target field
      cellStride,       // Cell stride used to save the cell data
      faceStride,       // Face stride used to save the face data
      bdryStride,       // Boundary stride used to save the cell data
      owners,           // Owners of each face
      FareaVec,         // Faces area vectors
      bdryValuesSource, // Cell values of the source field
      cellValuesTarget  // Cell values of the target
    );
    // Divide by the volume
    m_kernels[cpu_KERNELS]->VolFldDivideCellValuesByVolume
    (
      0,                 // Start index for the cell values
      mesh_->nCells()-1, // End Index for the cell values
      nComp_,           // Number of components
      cellStride,        // Cell stride used to save the fields
      mesh_->cVolumes(), // Cell volumes
      cellValuesTarget   // Cell values
    );
    // Apply the correct kernel to impose the boundary conditions
    for ( label pid=0; pid<(*fbp).nPatches(); ++pid )
    {
      switch ( (*fbp)[pid].type() )
      {
        // FIXED VALUE BOUNDARY CONDITIONS ----------------------------------
        case bcType_e::fixedValue:
        case bcType_e::fixedGradient:
        case bcType_e::empty:
        {
            // Local variables
            const label& lo                = ((*fbp)[pid].geom()).lo();
            const label& hi                = ((*fbp)[pid].geom()).hi();
            const label& nComp             = nComp_;
            const label&  nInternalFaces   = mesh_->nInternalFaces();
            const label& cellStride        = mesh_->nCells();
            const label&  faceStride       = mesh_->faceStride();
            const label&  bdryStride       = mesh_->nBoundaryFaces();
            const label* owners            = mesh_->ownersId();
            const grd_k* ofDist            = mesh_->OFdist();
            const grd_k* cCenters          = mesh_->Ccenters();
            const grd_k* fCenters          = mesh_->Fcenters();
            const scalar* cellValues        = this->cellValues();
                  scalar* boundaryValues    = this->bdryValues();
          // Call the kernel
          m_kernels[cpu_KERNELS]->VolFldBndSetBoundaryValuesGradFixedValue
          (
            lo,
            hi,
            nComp,
            nInternalFaces,
            cellStride,
            faceStride,
            bdryStride,
            owners,
            ofDist,
            cCenters,
            fCenters,
            arg.cellValues(),
            arg.bdryValues(),
            cellValues,
            boundaryValues
          );
          break;
        };
        // DO NOTHING BOUNDARY CONDITIONS -----------------------------------
        case bcType_e::calculated:
        {
          // Just do nothing
          __debug_printf__( "Just do nothing BC...\n" );
          break;
        }
        default:
        {
          std::cout << "FOUND a NO-OP BOUNDARY CONDITION!!!!" << std::endl;
          assert( false );
        };
      };
    };
    */
    return *this;
};

// Sum the input field to the internal field
template <class MemPool, typename T>
Foam::deviceVolumeField<MemPool, T>& Foam::deviceVolumeField<MemPool, T>::operator+=( Foam::deviceVolumeField<MemPool, T>& rhs )
{
    /*
    // Local variables
    const label& cell_lo        = 0;
    const label& cell_hi        = mesh_->nCells()-1;
    const label& bdry_lo        = 0;
    const label& bdry_hi        = mesh_->nBoundaryFaces()-1;
    const label& nComp          = nComp_;
    const label& cellStride     = mesh_->nCells();
    const label& bdryStride     = mesh_->nBoundaryFaces();
    const scalar* cellValues01   = rhs.cellValues();
    const scalar* bdryValues01   = rhs.bdryValues();
          scalar* cellValues02   = this->cellValues();
          scalar* bdryValues02   = this->bdryValues();
    // Check consistency of the operation
    assert( nComp == rhs.nComponents() );
    // Call the kernel
    m_kernels[cpu_KERNELS]->VolFldSumAccumulateInternalCells
    (
      cell_lo,      // Start index for the cell values
      cell_hi,      // End Index for the cell values
      nComp,        // Number of components
      cellStride,   // Stride used to save cell data
      cellValues01, // Cell values
      cellValues02  //
    );
    m_kernels[cpu_KERNELS]->VolFldSumAccumulateBoundaryCells
    (
      bdry_lo,        // Start index for the cell values
      bdry_hi,        // End Index for the cell values
      nComp,          // Number of components
      bdryStride,     // Stride used to save cell data
      bdryValues01,   // Cell values
      bdryValues02    //
    );
    // Update boundary definition to remember that are calculated
    /// UpdateBoundaryDefinition();
    */
    return *this;
};

// Subtract the input field from the internal field
template <class MemPool, typename T>
Foam::deviceVolumeField<MemPool, T>& Foam::deviceVolumeField<MemPool, T>::operator-=( Foam::deviceVolumeField<MemPool, T>& rhs )
{
    /*
    // Local variables
    const label& cell_lo         = 0;
    const label& cell_hi         = mesh_->nCells()-1;
    const label& bdry_lo         = 0;
    const label& bdry_hi         = mesh_->nBoundaryFaces()-1;
    const label& nComp           = nComp_;
    const label& cellStride      = mesh_->nCells();
    const label& bdryStride      = mesh_->nBoundaryFaces();
    const scalar* cellValues01    = rhs.cellValues();
    const scalar* bdryValues01    = rhs.bdryValues();
          scalar* cellValues02    = this->cellValues();
          scalar* bdryValues02    = this->bdryValues();
    // Check consistency of the operation
    assert( nComp == rhs.nComponents() );
    // Call the kernel
    m_kernels[cpu_KERNELS]->VolFldSubAccumulateInternalCells
    (
      cell_lo,      // Start index for the cell values
      cell_hi,      // End Index for the cell values
      nComp,        // Number of components
      cellStride,   // Stride used to save cell data
      cellValues01, // Cell values
      cellValues02  //
    );
    m_kernels[cpu_KERNELS]->VolFldSubAccumulateBoundaryCells
    (
      bdry_lo,        // Start index for the cell values
      bdry_hi,        // End Index for the cell values
      nComp,          // Number of components
      bdryStride,     // Stride used to save cell data
      bdryValues01,   // Cell values
      bdryValues02    //
    );
    // Update boundary definition to remember that are calculated
    /// UpdateBoundaryDefinition();
    */
    return *this;
};

// Multiply the input field to the internal field. This operation is valid only if the internal field has 3 components and the
// source field has 1 component. For the moment this is the only needed case to be handled
template <class MemPool, typename T>
Foam::deviceVolumeField<MemPool, T>& Foam::deviceVolumeField<MemPool, T>::operator*=( Foam::deviceVolumeField<MemPool, T>& rhs )
{
    /*
    // Local variables
    const label& cell_lo         = 0;
    const label& cell_hi         = mesh_->nCells()-1;
    const label& bdry_lo         = 0;
    const label& bdry_hi         = mesh_->nBoundaryFaces()-1;
    const label& nComp           = nComp_;
    const label& nComp01         = rhs.nComponents();
    const label& cellStride      = mesh_->nCells();
    const label& bdryStride      = mesh_->nBoundaryFaces();
    const scalar* cellValues01    = rhs.cellValues();
    const scalar* bdryValues01    = rhs.bdryValues();
          scalar* cellValues02    = this->cellValues();
          scalar* bdryValues02    = this->bdryValues();
    // Call the kernel
    m_kernels[cpu_KERNELS]->VolFldMulAccumulateInternalCells
    (
      cell_lo,      // Start index for the cell values
      cell_hi,      // End Index for the cell values
      nComp,        // Number of components
      cellStride,   // Stride used to save cell data
      cellValues01, // Cell values of the source field
      cellValues02  // Boundary values of the target field
    );
    m_kernels[cpu_KERNELS]->VolFldMulAccumulateBoundaryCells
    (
      bdry_lo,        // Start index for the cell values
      bdry_hi,        // End Index for the cell values
      nComp,          // Number of components
      bdryStride,     // Stride used to save cell data
      bdryValues01,   // Cell values of the source field
      bdryValues02    // Boundary values of the target field
    );
    */
    return *this;
};

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// Estimates the memory occupancy of the volume field arrays in bytes
template <typename T>
uint64 Foam::deviceVolumeFieldSize( fvMesh& mesh )
{
    uint64 bytesOccupancy = 0;

    // cellValues_ memory occupancy
    bytesOccupancy += mesh.nCells()*sizeof(T);

    // bdryValues_ memory occupancy
    // bytesOccupancy += mesh.nBoundaryFaces()*sizeof(T);

    return bytesOccupancy;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

template class Foam::deviceVolumeField<Foam::cpuMemoryPool, Foam::label>;
template class Foam::deviceVolumeField<Foam::cpuMemoryPool, Foam::scalar>;
template class Foam::deviceVolumeField<Foam::cpuMemoryPool, Foam::vector>;

#ifdef have_cuda
template class Foam::deviceVolumeField<Foam::cudaMemoryPool, Foam::label>;
template class Foam::deviceVolumeField<Foam::cudaMemoryPool, Foam::scalar>;
template class Foam::deviceVolumeField<Foam::cudaMemoryPool, Foam::vector>;
#endif

template uint64 Foam::deviceVolumeFieldSize<Foam::label> ( fvMesh& mesh );
template uint64 Foam::deviceVolumeFieldSize<Foam::scalar>( fvMesh& mesh );
template uint64 Foam::deviceVolumeFieldSize<Foam::vector>( fvMesh& mesh );

// ************************************************************************* //
