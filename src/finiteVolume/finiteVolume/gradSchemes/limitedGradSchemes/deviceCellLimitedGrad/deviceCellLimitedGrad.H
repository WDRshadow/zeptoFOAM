/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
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
    Foam::fv::deviceCellLimitedGrad

Group
    grpFvGradSchemes

Description
    cellLimitedGrad gradient scheme applied to a runTime selected base gradient
    scheme.

    The scalar limiter based on limiting the extrapolated face values
    between the maximum and minimum cell and cell neighbour values and is
    applied to all components of the gradient.

SourceFiles
    deviceCellLimitedGrad.C

\*---------------------------------------------------------------------------*/

#ifndef deviceCellLimitedGrad_H
#define deviceCellLimitedGrad_H

#include "deviceGradScheme.H"
#include "deviceField.H"
#include "deviceCellLimitedGradExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fv
{

/*---------------------------------------------------------------------------*\
                       Class deviceCellLimitedGrad Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceCellLimitedGrad
:
    public fv::deviceGradScheme<Type>
{
    // Private Data

        //- Executor associated with deviceCellLimitedGrad. (CPU, GPU, openMP, etc.)
        static deviceCellLimitedGradExecutor exec_;

        tmp<fv::deviceGradScheme<Type>> basicGradScheme_;

        //- Limiter coefficient
        const scalar k_;

    // Private Member Functions

        void limitGradient
        (
            const deviceField<scalar>& limiter,
            deviceField<vector>& gIf
        ) const;

        void limitGradient
        (
            const deviceField<vector>& limiter,
            deviceField<tensor>& gIf
        ) const;

        //- No copy construct
        deviceCellLimitedGrad(const deviceCellLimitedGrad&) = delete;

        //- No copy assignment
        void operator=(const deviceCellLimitedGrad&) = delete;


public:

    //- RunTime type information
    TypeName("cellLimited");


    // Constructors

        //- Construct from mesh and schemeData
        deviceCellLimitedGrad(const fvMesh& mesh, Istream& schemeData)
        :
            deviceGradScheme<Type>(mesh),
            basicGradScheme_(fv::deviceGradScheme<Type>::New(mesh, schemeData)),
            k_(readScalar(schemeData))
        {
            if (k_ < 0 || k_ > 1)
            {
                FatalIOErrorInFunction(schemeData)
                    << "coefficient = " << k_
                    << " should be >= 0 and <= 1"
                    << exit(FatalIOError);
            }
        }


    // Member Functions

        //- Return the gradient of the given field to the gradScheme::grad
        //  for optional caching
        virtual tmp
        <
            deviceGeometricField
            <typename outerProduct<vector, Type>::type, fvPatchField, volMesh>
        > calcGrad
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& vsf,
            const word& name
        ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceCellLimitedGrad.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
