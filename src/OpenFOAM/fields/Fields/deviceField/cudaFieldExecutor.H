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
    cudaFieldExecutor

Description
    Cuda visitor of the deviceField class

SourceFiles
    cudaFieldExecutor.H
    cudaFieldExecutor.cu
*/


#ifndef cuda_Field_Executor_H
#define cuda_Field_Executor_H

#include "tmp.H"

namespace Foam
{

// Forward Declarations
template<class Type> class deviceField;


class cudaFieldExecutor
{
public:

    cudaFieldExecutor() {};

    ~cudaFieldExecutor() {};

    template<typename Type>
    void negate(deviceField<Type>& fld) const;

    template<typename Type>
    void sumProd
    (
        const deviceField<Type>& fld1,
        const deviceField<Type>& fld2,
        scalar& result
    ) const;

    template<typename Type>
    void component
    (
        const deviceField<Type>& fld,
        deviceField<typename Foam::deviceField<Type>::cmptType>& fldCmpt,
        const label direction
    ) const;

    template<typename Type>
    void replace
    (
        deviceField<Type>& fld,
        const deviceField<typename Foam::deviceField<Type>::cmptType>& fldCmpt,
        const label direction
    ) const;

    template<typename Type>
    void replace
    (
        deviceField<Type>& fld,
        const label direction,
        const scalar value
    ) const;

    template<typename Type>
    void magExecutor
    (
        const deviceField<Type>& fld,
        deviceField<typename typeOfMag<Type>::type>& res
    ) const;

    template<typename Type>
    void cmptMultiplyExecutor
    (
        const deviceField<Type>& fld1,
        const deviceField<Type>& fld2,
        deviceField<Type>& res
    ) const;

    template<typename Type>
    void sumMag
    (
        const deviceField<Type>& fld,
        scalar& result
    ) const;

    template<typename Type>
    void average
    (
        const deviceField<Type>& fld,
        Type& result
    ) const;

    template<typename Type>
    void sum
    (
        const deviceField<Type>& fld,
        Type& result
    ) const;

    template<typename Type>
    void reciprocal
    (
        deviceField<Type>& fld
    ) const;

    template<typename Type>
    void add
    (
        deviceField<Type>& fld1,
        const deviceField<Type>& fld2
    ) const;

    template<typename Type>
    void subtract
    (
        deviceField<Type>& fld1,
        const deviceField<Type>& fld2
    ) const;

    template<typename Type>
    void mul
    (
        deviceField<Type>& fld1,
        const deviceField<scalar>& fld2
    ) const;

    template<typename Type>
    void divide
    (
        deviceField<Type>& fld1,
        const deviceField<scalar>& fld2
    ) const;

    template<typename Type>
    void add
    (
        deviceField<Type>& fld,
        const Type& value
    ) const;

    template<typename Type>
    void scale
    (
        deviceField<Type>& fld,
        const scalar& value
    ) const;

    template<typename Type>
    void lerp
    (
        const deviceField<Type>& fldA,
        const deviceField<Type>& fldB,
        const deviceField<scalar>& fldC,
        deviceField<Type>& fldD
    ) const;

    void neg
    (
        const deviceField<scalar>& fldA,
        deviceField<scalar>& fldB
    ) const;

    void min
    (
        const deviceField<scalar>& fldA,
        scalar& minVal
    ) const;

    void max
    (
        const deviceField<scalar>& fldA,
        scalar& maxVal
    ) const;

    void min
    (
        const deviceField<scalar>& fldA,
        scalar val,
        deviceField<scalar>& fldB
    ) const;

    void max
    (
        const deviceField<scalar>& fldA,
        scalar  val,
        deviceField<scalar>& fldB
    ) const;

    void max
    (
        const deviceField<scalar>& fldA,
        const deviceField<scalar>& fldB,
        deviceField<scalar>& fldC
    ) const;

    void min
    (
        const deviceField<scalar>& fldA,
        const deviceField<scalar>& fldB,
        deviceField<scalar>& fldC
    ) const;

    void pos0
    (
        const deviceField<scalar>& fldA,
        deviceField<scalar>& fldB
    ) const;

    void pos
    (
        const deviceField<scalar>& fldA,
        deviceField<scalar>& fldB
    ) const;

    void sqrt
    (
        const deviceField<scalar>& fldA,
        deviceField<scalar>& fldB
    ) const;

    void innerVec
    (
        const deviceField<vector>& fld1,
        const deviceField<vector>& fld2,
              deviceField<scalar>& result
    ) const;

    template<typename Type>
    void sqrExecutor
    (
        const deviceField<Type>& fld,
        deviceField<typename outerProduct1<Type>::type>& res
    ) const;

    void constDividedByField
    (
        const scalar s,
        deviceField<scalar>& fld
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

