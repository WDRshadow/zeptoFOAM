/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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
    deviceGeometricField

Description
    Base class designed to abstract the concept of fields.

SourceFiles
    deviceGeometricField.H
*/

#ifndef device_Mirror_Field_H
#define device_Mirror_Field_H

#include "deviceMesh.H"
#ifdef have_cuda
#include "cudaField.H"
#endif
#include "cpuField.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class deviceGeometricField Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField>
class deviceGeometricField
{
protected:

    // Field name
    word fieldName_;

    // Pointer to the mesh object
    const deviceMesh<deviceField>& mesh_;

    // Pointer to the mesh boundaries descriptor
    // const mshBnd_t& mbp_;

public:

    //  base constructor for fields
    //  MemPool& pool                   : reference to the memory pool
    //  deviceMesh<deviceField>& mesh : reference to the mesh object
    //  mshBnd_t& mbp                   : reference to the mesh boundary patches
    deviceGeometricField(const word& fieldName, deviceMesh<deviceField>& mesh ): // , mshBnd_t& mbp ):
        fieldName_(fieldName),
        mesh_(mesh)  // ,
        // mbp_(mbp)
    {};

    // Utility function used to obtain the mesh boundary patches used by used by the field
    // const  mshBnd_t& meshBoundaries() const { return mbp_; };

    // Utility function used to obtain the field name
    const word& fieldName() const { return fieldName_; };

    // Utility function used to obtain the memory pool object used by the field
    // const MemPool* pool() const { return MemPool::getInstance(); };

    // Utility function used to obtain the mesh object used by the field
    const deviceMesh<deviceField>& mesh() const { return mesh_; };

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

