/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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

Description
    Cell to face interpolation scheme. Included in fvMesh.

\*---------------------------------------------------------------------------*/

#include "deviceSurfaceInterpolation.H"
#include "deviceMesh.H"
#include "deviceSurfaceField.H"

// * * * * * * * * * * * * * * * * Constructors * * * * * * * * * * * * * * //

template <template<class> class deviceField>
Foam::deviceSurfaceInterpolation<deviceField>::deviceSurfaceInterpolation(const deviceMesh<deviceField>& mesh)
:
    mesh_(mesh),
    weights_(nullptr),
    deltaCoeffs_(nullptr)
{}


// * * * * * * * * * * * * * * * * Destructor * * * * * * * * * * * * * * * //

template <template<class> class deviceField>
Foam::deviceSurfaceInterpolation<deviceField>::~deviceSurfaceInterpolation()
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::deviceSurfaceInterpolation<Foam::cudaField>;
#else
template class Foam::deviceSurfaceInterpolation<Foam::cpuField>;
#endif


// ************************************************************************* //
