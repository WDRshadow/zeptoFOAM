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


namespace Foam
{

#define deviceField deviceField
#define deviceField deviceField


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
    void dot
    (
        const deviceField<Type>& fld1,
        const deviceField<Type>& fld2,
        scalar& result
    ) const;

    template<typename Type>
    void axpy
    (
        deviceField<Type>& fldy,
        const deviceField<Type>& fldx,
        const scalar alpha
    ) const;

    template<typename Type>
    void aypx
    (
        deviceField<Type>& fldy,
        const deviceField<Type>& fldx,
        const scalar beta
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
    void normL1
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

    template<typename Type>
    void neg
    (
        const deviceField<Type>& fldA,
        deviceField<Type>& fldB
    ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

