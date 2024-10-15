/*---------------------------------------------------------------------------*-------------------------------------------------------------------------------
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
    cudakOmegaSSTDESExecutor

Description
    cuda visitor of the devicekOmegaSSTDES class

SourceFiles
    cudakOmegaSSTDESExecutor.H
    cudakOmegaSSTDESExecutor.cu
*/

#ifndef cuda_kOmegaSSTDES_Executor_H
#define cuda_kOmegaSSTDES_Executor_H

#include "deviceField.H"

namespace Foam
{

class cudakOmegaSSTDESExecutor
{
public:

    cudakOmegaSSTDESExecutor() {};

    ~cudakOmegaSSTDESExecutor() {};

    void correctNutExecutor
    (
        const deviceField<tensor>& gradU,
        deviceField<scalar>& S2
    ) const;

    void rExecutor
    (
        const scalar kappa,
        const deviceField<scalar>& nur,
        const deviceField<scalar>& magGradU,
        const deviceField<scalar>& y,
        deviceField<scalar>& tr
    ) const;

    void computeCDkOmegaExecutor
    (
        const scalar alphaOmega2,
        const deviceField<vector>& gradk,
        const deviceField<vector>& gradOmega,
        const deviceField<scalar>& omega,
        deviceField<scalar>& CDkOmega
    ) const;

    void computeS2Executor
    (
        const deviceField<scalar>& dTilda,
        const deviceField<scalar>& lengthScaleRAS,
        const deviceField<scalar>& Ssigma,
        deviceField<scalar>& S2
    ) const;

    void computeNegdTMinusLSRASExecutor
    (
        const deviceField<scalar>& dTilda,
        const deviceField<scalar>& lengthScaleRAS,
        deviceField<scalar>& result
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

