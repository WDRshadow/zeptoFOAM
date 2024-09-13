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
    cudakOmegaSSTBaseExecutor

Description
    cuda visitor of the devicekOmegaSSTBase class

SourceFiles
    cudakOmegaSSTBaseExecutor.H
    cudakOmegaSSTBaseExecutor.cu
*/

#ifndef cuda_kOmegaSSTBase_Executor_H
#define cuda_kOmegaSSTBase_Executor_H

#include "deviceField.H"
#include "devicePrimitiveFieldsFwd.H"
#include "deviceVolFieldsFwd.H"

namespace Foam
{

// Forward Declarations

class cudakOmegaSSTBaseExecutor
{
public:

    cudakOmegaSSTBaseExecutor() {};

    ~cudakOmegaSSTBaseExecutor() {};

    template <class rhoField>
    void F1
    (
        scalar betaStar,
        const deviceVolScalarField& cdkOmega,
        const deviceVolScalarField& k,
        const deviceVolScalarField& mu,
        const deviceVolScalarField& omega,
        const deviceVolScalarField& y,
        const rhoField& rho,
        scalar alphaOmega2,
        tmp<deviceVolScalarField> F1result
    ) const;

    template <class rhoField>
    void F2
    (
        scalar betaStar,
        const deviceVolScalarField& k,
        const deviceVolScalarField& mu,
        const deviceVolScalarField& omega,
        const deviceVolScalarField& y,
        const rhoField& rho,
        tmp<deviceVolScalarField> F2result
    ) const;

    template <class rhoField>
    void F3
    (
        const deviceVolScalarField& mu,
        const deviceVolScalarField& omega,
        const deviceVolScalarField& y,
        const rhoField& rho,
        tmp<deviceVolScalarField> F3result
    ) const;

    void S2
    (
        const deviceVolTensorField& gradU,
        tmp<deviceVolScalarField> S2result
    ) const;

    void GbyNu0
    (
        const deviceVolTensorField& gradU,
        tmp<deviceScalarField> GbyNu0result
    ) const;

    void GbyNu
    (
        const deviceScalarField& GbyNu0,
        const deviceScalarField& F2,
        const deviceScalarField& S2,
        const deviceVolScalarField& omega,
        scalar a1,
        scalar b1,
        scalar c1,
        scalar betaStar,
        tmp<deviceScalarField> GbyNu0result
    ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
