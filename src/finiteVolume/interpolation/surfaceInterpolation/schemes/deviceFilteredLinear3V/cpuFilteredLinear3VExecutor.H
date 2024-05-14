/*---------------------------------------------------------------------------*  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     |
    \  /    A nd           | www.openfoam.com
     \/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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
    cpuFilteredLinear3VExecutor

Description
    cpu visitor of the deviceFilteredLinear3V class

SourceFiles
    cpuFilteredLinear3VExecutor.H
    cpuFilteredLinear3VExecutor.C
*/

#ifndef cpu_FilteredLinear3V_Executor_H
#define cpu_FilteredLinear3V_Executor_H

#include "deviceMesh.H"
#include "deviceGeometricField.H"
#include "devicefvcGrad.H"

namespace Foam
{

// Forward Declarations

class cpuFilteredLinear3VExecutor
{
public:

    cpuFilteredLinear3VExecutor() {};

    ~cpuFilteredLinear3VExecutor() {};

    void filteredLinear3VWeightsCalculation
    (
        deviceField<scalar>& pWeights,
        const deviceField<scalar>& CDweightsInt,
        const deviceField<scalar>& faceFluxInt
    ) const;

    void filteredLinear3VCalcLimiter
    (
        const scalar k,
        const deviceField<label>& owner,
        const deviceField<label>& neighbour,
        const deviceField<vector>& C,
        const deviceField<vector>& vfInt,
        const deviceField<tensor>& gradcInt,
        deviceField<scalar>& pLim
    ) const;

    void filteredLinear3VCalcBouLimiter
    (
        const scalar k,
        const deviceField<vector>& plPhiP,
        const deviceField<vector>& plPhiN,
        const deviceField<tensor>& pGradcP,
        const deviceField<tensor>& pGradcN,
        deviceField<vector>& pd,
        deviceField<scalar>& pbLim
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

