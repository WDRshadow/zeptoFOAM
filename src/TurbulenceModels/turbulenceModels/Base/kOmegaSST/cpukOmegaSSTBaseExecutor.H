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
    cpukOmegaSSTBaseExecutor

Description
    cpu visitor of the devicekOmegaSSTBase class

SourceFiles
    cpukOmegaSSTBaseExecutor.H
    cpukOmegaSSTBaseExecutor.C
*/

#ifndef cpu_kOmegaSSTBase_Executor_H
#define cpu_kOmegaSSTBase_Executor_H

#include "deviceField.H"

namespace Foam
{

// Forward Declarations

template<class BasicEddyViscosityModel>
class cpukOmegaSSTBaseExecutor
{
public:

    typedef typename BasicEddyViscosityModel::alphaField alphaField;
    typedef typename BasicEddyViscosityModel::rhoField rhoField;
    typedef typename BasicEddyViscosityModel::transportModel transportModel;

    cpukOmegaSSTBaseExecutor() {};

    ~cpukOmegaSSTBaseExecutor() {};

    void F1
    (
        const deviceField<tensor>& gradU,
        deviceField<tensor>& sdVf
    ) const;

    void magSqrGUkOmegaSSTBase
    (
        const deviceField<tensor>& gradU,
        const deviceField<tensor>& sdVf,
        deviceField<scalar>& magSqrSdVf,
        deviceField<scalar>& magSqrSymmGU
    ) const;

    void kRetkOmegaSSTBase
    (
        const scalar Ck,
        const scalar Cw,
        const deviceField<scalar>& delta,
        const deviceField<scalar>& magSqrSdVf,
        const deviceField<scalar>& magSqrSymmGU,
        deviceField<scalar>& kRet
    ) const;

    void correctNut
    (
        const scalar Ck,
        const deviceField<scalar>& delta,
        const deviceField<scalar>& k,
        deviceField<scalar>& nut
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
