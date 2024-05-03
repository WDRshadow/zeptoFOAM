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
    cudaPatchFieldExecutor

Description
    cuda visitor of the devicePatchField class

SourceFiles
    cudaPatchFieldExecutor.H
    cudaPatchFieldExecutor.cu
*/

#ifndef cuda_PatchField_Executor_H
#define cuda_PatchField_Executor_H

#include "deviceField.H"

namespace Foam
{

// Forward Declarations
template<typename T> class devicePatchField;

class cudaPatchFieldExecutor
{
public:

    cudaPatchFieldExecutor() {};

    ~cudaPatchFieldExecutor() {};

    template <typename T>
    void computeGradientOnBoundaryFace
    (
        const devicePatchField<T>& patchField,
        deviceField<T>& fld
    ) const;

    template <typename T>
    void computePatchInternalField
    (
        const devicePatchField<T>& patchField,
        const deviceField<T>& internalField,
        deviceField<T>& pfld
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

