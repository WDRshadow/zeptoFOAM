/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "deviceLaplacianScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Define the constructor function hash tables

#define makedeviceLaplacianGTypeScheme(deviceField, Type, GType)                                    \
    typedef deviceLaplacianScheme<deviceField, Type, GType> deviceLaplacianScheme##deviceField##Type##GType;     \
    defineTemplateRunTimeSelectionTable(deviceLaplacianScheme##deviceField##Type##GType, Istream);

#define makedeviceLaplacianScheme(deviceField, Type)                                                \
    makedeviceLaplacianGTypeScheme(deviceField, Type, scalar);                                      \
    makedeviceLaplacianGTypeScheme(deviceField, Type, symmTensor);                                  \
    makedeviceLaplacianGTypeScheme(deviceField, Type, tensor);

makedeviceLaplacianScheme(cpuField, scalar);
makedeviceLaplacianScheme(cpuField, vector);
// makeLaplacianScheme(sphericalTensor);
// makeLaplacianScheme(symmTensor);
// makeLaplacianScheme(tensor);
#ifdef have_cuda
makedeviceLaplacianScheme(cudaField, scalar);
makedeviceLaplacianScheme(cudaField, vector);
// makeLaplacianScheme(sphericalTensor);
// makeLaplacianScheme(symmTensor);
// makeLaplacianScheme(tensor);
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
