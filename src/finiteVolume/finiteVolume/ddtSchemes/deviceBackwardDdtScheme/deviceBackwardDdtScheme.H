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

Class
    Foam::fv::deviceBackwardDdtScheme

Group
    grpFvDdtSchemes

Description
    Second-order backward-differencing ddt using the current and
    two previous time-step values.

SourceFiles
    deviceBackwardDdtScheme.C
    cpuBackwardDdtScheme.C
    cudaBackwardDdtScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceBackwardDdtScheme_H
#define deviceBackwardDdtScheme_H

#include "deviceDdtScheme.H"
#include "deviceBackwardDdtSchemeExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                       Class deviceBackwardDdtScheme Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceBackwardDdtScheme
:
    public deviceDdtScheme<Type>
{
    // Private Member Functions

        // Executor associated with deviceBackwardDdtScheme. (CPU, GPU, openMP, etc.)
        static deviceBackwardDdtSchemeExecutor exec_;

        //- No copy construct
        deviceBackwardDdtScheme(const deviceBackwardDdtScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceBackwardDdtScheme&) = delete;

        //- Return the current time-step
        scalar deltaT_() const;

        //- Return the previous time-step
        scalar deltaT0_() const;

        //- Return the previous time-step or GREAT if the old timestep field
        //  wasn't available in which case Euler ddt is used
        template<class GeoField>
        scalar deltaT0_(const GeoField&) const;


public:

    //- Runtime type information
    TypeName("backward");


    // Constructors

        //- Construct from mesh
        deviceBackwardDdtScheme(const fvMesh& mesh)
        :
            deviceDdtScheme<Type>(mesh)
        {}

        //- Construct from mesh and Istream
        deviceBackwardDdtScheme(const fvMesh& mesh, Istream& is)
        :
            deviceDdtScheme<Type>(mesh, is)
        {
            if (is.good() && !is.eof())
            {
                is >> this->ddtPhiCoeff_;
            }
        }

    // Member Functions

        //- Return mesh reference
        const fvMesh& mesh() const
        {
            return fv::deviceDdtScheme<Type>::mesh();
        }

        tmp<deviceFvMatrix<Type>> fvmDdt
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        typedef typename deviceDdtScheme<Type>::fluxFieldType fluxFieldType;

        tmp<fluxFieldType> fvcDdtPhiCorr
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& U,
            const fluxFieldType& phi
        );

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
   #include "deviceBackwardDdtScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
