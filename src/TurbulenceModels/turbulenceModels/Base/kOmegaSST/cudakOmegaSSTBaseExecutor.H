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
        const deviceVolScalarField& k,
        const deviceVolScalarField& omega,
		const deviceVolScalarField& y,
        const rhoField& rho,
        scalar alphaOmega2,
		tmp<deviceVolScalarField> F1result
    ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
