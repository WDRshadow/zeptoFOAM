/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2020-2023 OpenCFD Ltd.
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

InNamespace
    Foam

Description
    3D tensor transformation operations.

\*---------------------------------------------------------------------------*/

#ifndef Foam_device_Transform_H
#define Foam_device_Transform_H

#include "deviceField.H"
#include "tensor.H"
#include "mathematicalConstants.H"
#include <type_traits>
#include "deviceTransformExecutor.H"
#include "kernels.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

#ifdef have_cuda
static deviceTransformExecutor deviceTransformExec = cudaTransformExecutor();
#else
static deviceTransformExecutor deviceTransformExec = cpuTransformExecutor();
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

inline void transform(const deviceField<tensor>& tt, deviceField<scalar>& val)
{
    Info << "dummy transformation" << endl;
}
inline void transform(const deviceField<tensor>& tt, deviceField<tensor>& val)
{
    Info << "dummy transformation" << endl;
}

//- Use rotational tensor to transform a vector.
//  Same as (rot & v)
inline void transform
(
    const deviceField<tensor>& tt,
    deviceField<vector>& v
)
{

    std::visit
    (
        [
            &tt,
            &v
        ]
        (const auto& exec)
        {
            exec.transformTensorVector
            (
                tt,
                v
            );
        },
        deviceTransformExec
    );
    deviceSynchronize();

}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
