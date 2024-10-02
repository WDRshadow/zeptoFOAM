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

Class
    cpuFvMatrixExecutor

Description
    cpu visitor of the deviceFvMatrix class

SourceFiles
    cpuFvMatrixExecutor.H
    cpuFvMatrixExecutor.C
*/

#ifndef cpu_FvMatrix_Executor_H
#define cpu_FvMatrix_Executor_H

#include "deviceField.H"
#include "deviceMesh.H"
#include "FieldField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations

template<template<class> class Field, class Type>
class FieldField;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

class cpuFvMatrixExecutor
{
public:

    cpuFvMatrixExecutor() {};

    ~cpuFvMatrixExecutor() {};

    template <class Type>
    void coupledPatchRelax
    (
        const label beginFace,
        const deviceField<label>& owner,
        const deviceField<Type>& iCoeffs,
        const deviceField<Type>& pCoeffs,
        deviceField<scalar>& D,
        deviceField<scalar>& sumOff
    ) const;

    template<class Type>
    void nonCoupledPatchRelax
    (
        const label beginFace,
        const deviceField<label>& owner,
        const deviceField<Type>& iCoeffs,
        deviceField<scalar>& D
    ) const;

    void diagRelax
    (
        const deviceField<scalar>& sumOff,
        deviceField<scalar>& D
    ) const;

    template<class Type>
    void coupledPatchUnrelax
    (
        const label beginFace,
        const deviceField<label>& owner,
        const deviceField<Type>& iCoeffs,
        deviceField<scalar>& D
    ) const;

    template<class Type>
    void nonCoupledPatchUnrelax
    (
        const label beginFace,
        const deviceField<label>& owner,
        const deviceField<Type>& iCoeffs,
        deviceField<scalar>& D
    ) const;

    template<class Type>
    void setReference
    (
        const label celli,
        const Type& value,
        deviceField<Type>& source,
        deviceField<scalar>& diag
    ) const;

    void addBoundaryDiagToInternalField
    (
        const label beginFace,
        const label size,
        const deviceField<label>& owner,
        const deviceField<scalar>& internalCoeffs,
        deviceField<scalar>& diag
    ) const;

    template<class Type>
    void addCmptAvBoundaryDiagToInternalField
    (
        const label beginFace,
        const label size,
        const deviceField<label>& owner,
        const deviceField<Type>& internalCoeffs,
        deviceField<scalar>& diag
    ) const;

    template<class Type>
    void addToSource
    (
        const label beginFace,
        const label size,
        const deviceField<label>& owner,
        const deviceField<Type>& pbc,
        deviceField<Type>& source
    ) const;

    template<class Type>
    void coupledAddToSource
    (
        const label beginFace,
        const label size,
        const deviceField<label>& owner,
        const deviceField<Type>& pbc,
        const deviceField<Type>& pnf,
        deviceField<Type>& source
    ) const;

    void addToInternalField
    (
        const label beginFace,
        const label size,
        const deviceField<label>& owner,
        const deviceField<scalar>& pf,
        deviceField<scalar>& intf
    ) const;

    template<class Type>
    void setMatrix
    (
        const label nIntFaces,
        const deviceField<label> cellLabels,
        const deviceField<label> cellFaces,
        const deviceField<label> cellFacesStart,
        const deviceField<label> faceColoring,
        const deviceField<label> extFacesToPatch,
        const deviceField<label> globToLocFaceIdx,
        const deviceField<label> owner,
        const deviceField<label> neighbour,
        const deviceField<Type> values,
        deviceField<scalar>& upper,
        deviceField<scalar>& lower,
        deviceField<Type>& source,
        FieldField<deviceField, Type>& internalCoeffs,
        FieldField<deviceField, Type>& boundaryCoeffs
    ) const;

    template<class Type>
    void setVectors
    (
        const deviceField<label>& cellLabels,
        const deviceField<Type>& values,
        const deviceField<scalar>& diag,
        deviceField<Type>& psi,
        deviceField<Type>& source
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

