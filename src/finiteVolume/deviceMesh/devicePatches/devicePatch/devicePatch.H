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

#include "label.H"
#include "word.H"
#include "scalar.H"
#include "vector.H"
#include "error.H"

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

public:

    // Default constructor for the class
    devicePatch();

    // Constructor for the class
    devicePatch
    (
       const word& name,
       const word& type,
       label       index,
       label       begin,
       label       end
    );

    // Default destructor for the class
    ~devicePatch() = default;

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
    template <template<class> class deviceField>
    void makeWeights(deviceField<scalar>& w) const
    {
        w = 1.0;
    }

    //- Correct patch deltaCoeffs
    template <template<class> class deviceField>
    void makeDeltaCoeffs(deviceField<scalar>& w) const
    {}

    //- Correct patch non-ortho deltaCoeffs
    template <template<class> class deviceField>
    void makeNonOrthoDeltaCoeffs(deviceField<scalar>& w) const
    {}

    //- Correct patch non-ortho correction vectors
    template <template<class> class deviceField>
    void makeNonOrthoCorrVectors(deviceField<vector>& w) const
    {}

    //- Return true if patch is coupled
    virtual bool coupled()
    {
        return false;
    }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
