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
    cpufvcSurfaceIntegrateExecutor

Description
    cpu visitor of the devicefvcSurfaceIntegrate class

SourceFiles
    cpufvcSurfaceIntegrateExecutor.H
    cpufvcSurfaceIntegrateExecutor.C
*/

#ifndef cpu_fvcSurfaceIntegrate_Executor_H
#define cpu_fvcSurfaceIntegrate_Executor_H

#include "fvMesh.H"
#include "extrapolatedCalculatedFvPatchFields.H"
#include "deviceGeometricField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvc
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Forward Declarations

class cpufvcSurfaceIntegrateExecutor
{
public:

    cpufvcSurfaceIntegrateExecutor() {};

    ~cpufvcSurfaceIntegrateExecutor() {};


    template<class Type>
    void fvcSurfaceIntegrateInternal
    (
        const label nInternalFaces,
        const deviceField<label>& owner,
        const deviceField<label>& neighbour,
        const deviceField<Type>& ssfi,
        deviceField<Type>& vfi
    ) const;

    template<class Type>
    void fvcSurfaceIntegrateBoundary
    (
        const label beginFace,
        const label patchSize,
        const deviceField<label>& owner,
        const deviceField<Type>& bssf,
        deviceField<Type>& vfi
    ) const;

    template<class Type>
    void fvcSurfaceSumIntegral
    (
        const label nIntFaces,
        const deviceField<label>& own,
        const deviceField<label>& neigh,
        const deviceField<Type>& ssf,
        deviceField<Type>& vf
    ) const;

    template<class Type>
    void fvcSurfaceSumBoundary
    (
        const deviceField<label>& faceCells,
        const deviceField<Type>& pssf,
        deviceField<Type>& vf
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}  // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

