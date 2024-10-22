/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2018 OpenFOAM Foundation
    Copyright (C) 2020-2023 OpenCFD Ltd.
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
    class devicePatch

Description
    Definition of an object used to handle the data needed to define a
    a single boundary patch (geometry description only).

SourceFiles
    devicePatch.H
    devicePatch.C
*/

#ifndef device_Patch_H
#define device_Patch_H

#include "fvMesh.H"
#include "deviceField.H"


namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class devicePatch Declaration
\*---------------------------------------------------------------------------*/

class devicePatch
{

protected:

    // Name of the boundary patch
    word name_;

    // kind of the boundary patch
    word type_;

    // Index of the boundary patch
    label index_;

    // First face index of the boundary patch
    label begin_;

    // Last face index of the boundary patch
    label end_;

    // Number of faces of the boundary patch
    label size_;

    // Local reference to OpneFOAM mesh
    fvMesh& mesh_;

    // Owner cells of the patch faces
    deviceField<label> faceCells_;

    // Compute cellFaces_, cellFacesStart_ and faceColoring_ from FOAM mesh
    void getCellFaces() const;

public:

    // Concatenation of all cell faces of the patch adjacent cells
    mutable deviceField<label>* cellFaces_;

    // Start index of cell faces in cellFaces_
    mutable deviceField<label>* cellFacesStart_;

    // cellFaces_ coloring array that indicates the colour of the face
    // (necessary to mantain order in parallel algorithms)
    mutable deviceField<label>* faceColoring_;

    // Default constructor for the class
    //devicePatch();

    // Constructor for the class
    devicePatch
    (
       const word& name,
       const word& type,
       label       index,
       label       begin,
       label       end,
       fvMesh&  mesh
    );

    // Default destructor for the class
    ~devicePatch();

    // Name of the boundary patch
    const word& name() const
    {
        return name_;
    };

    // Kind of the patch
    const word& type() const
    {
        return type_;
    };

    // Index of the boundary patch
    const label& index() const
    {
        return index_;
    };

    // Lower index in the patch
    const label& begin() const
    {
        return begin_;
    };

    // Higher index in the patch
    const label& end() const
    {
        return end_;
    };

    // Number of faces in the current boundary patch
    label size() const
    {
        return size_;
    };

    //- Make patch weighting factors
    void makeWeights(deviceField<scalar>& w) const
    {
        w = 1.0;
    }

    //- Correct patch deltaCoeffs
    void makeDeltaCoeffs(deviceField<scalar>& w) const
    {}

    //- Correct patch non-ortho deltaCoeffs
    void makeNonOrthoDeltaCoeffs(deviceField<scalar>& w) const
    {}

    //- Correct patch non-ortho correction vectors
    void makeNonOrthoCorrVectors(deviceField<vector>& w) const
    {}

    //- Return true if patch is coupled
    virtual bool coupled()
    {
        return false;
    }

    // Return Owner cells of the patch faces
    const deviceField<label>& faceCells() const
    {
        return faceCells_;
    }

    // Returns the list of the faces per cell
    const deviceField<label>& cellFaces() const;

    // Return start index of cell faces in cellFaces_
    const deviceField<label>& cellFacesStart() const;

    // Return face coloring
    const deviceField<label>& faceColoring() const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
