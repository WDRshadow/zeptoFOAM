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

#ifndef device_Geometric_Field_H
#define device_Geometric_Field_H

#include "deviceMesh.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class deviceGeometricField Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField>
class deviceGeometricField
:
    public refCount
{
protected:

    // Field name
    word name_;

    // Pointer to the mesh object
    const deviceMesh<deviceField>& mesh_;

public:

    //  base constructor for fields
    //  MemPool& pool                 : reference to the memory pool
    //  deviceMesh<deviceField>& mesh : reference to the mesh object
    deviceGeometricField(const word& name, const deviceMesh<deviceField>& mesh ):
        name_(name),
        mesh_(mesh)
    {};

    // Utility function used to obtain the field name
    const word& name() const 
    { 
        return name_; 
    };

    void rename(const word& name) 
    {
        name_ = name;
    }

    // Utility function used to obtain the mesh object used by the field
    const deviceMesh<deviceField>& mesh() const 
    { 
        return mesh_; 
    };
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

