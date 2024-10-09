/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
    Copyright (C) 2023-2024 Cineca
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
    Foam::fv::deviceLimitedSnGrad

Group
    grpFvSnGradSchemes

Description
    Surface gradient scheme with limited explicit non-orthogonal correction.

    The limiter is controlled by a coefficient with a value between 0 and 1
    which when 0 switches the correction off and the scheme behaves as
    \c uncorrected \c snGrad, when set to 1 the full correction of the
    selected scheme is used and the scheme behaves as \c corrected \c snGrad,
    and when set to 0.5 the limiter is calculated such that the non-orthogonal
    component does not exceed the orthogonal component.

Usage
    Minimal example by using \c system/fvSchemes:
    \verbatim
    snGradSchemes
    {
        snGrad(<term>)       limited <corrected scheme> <coefficient>;

        // Backward compatibility
        snGrad(<term>)       limited <coefficient>;
    }
    \endverbatim

SourceFiles
    deviceLimitedSnGrad.C

\*---------------------------------------------------------------------------*/

#ifndef devicLimitedSnGrad_H
#define devicLimitedSnGrad_H

#include "deviceCorrectedSnGrad.H"
#include "deviceLimitedSnGradExecutor.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                        Class deviceLimitedSnGrad Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceLimitedSnGrad
:
    public deviceSnGradScheme<Type>
{
    // Executor associated with deviceLimitedSnGrad. (CPU, GPU, openMP, etc.)
    static deviceLimitedSnGradExecutor exec_;

    // Private Data

        //- Type of correction scheme
        tmp<deviceSnGradScheme<Type>> correctedScheme_;

        //- Limiter coefficient
        scalar limitCoeff_;

    // Private Member Functions

        //- No copy assignment
        void operator=(const deviceLimitedSnGrad&) = delete;

        //- Lookup function for the corrected to support backward compatibility
        //- of dictionary specification
        tmp<deviceSnGradScheme<Type>> lookupCorrectedScheme(Istream& schemeData)
        {
            token nextToken(schemeData);

            if (nextToken.isNumber())
            {
                limitCoeff_ = nextToken.number();
                return tmp<deviceSnGradScheme<Type>>
                (
                    new deviceCorrectedSnGrad<Type>(this->mesh())
                );
            }
            else
            {
                schemeData.putBack(nextToken);
                tmp<deviceSnGradScheme<Type>> tcorrectedScheme
                (
                    fv::deviceSnGradScheme<Type>::New(this->mesh(), schemeData)
                );

                schemeData >> limitCoeff_;

                return tcorrectedScheme;
            }
        }

public:

    //- Runtime type information
    TypeName("limited");


    // Constructors

        //- Construct from mesh
        deviceLimitedSnGrad(const fvMesh& mesh)
        :
            deviceSnGradScheme<Type>(mesh),
            correctedScheme_(new deviceCorrectedSnGrad<Type>(this->mesh())),
            limitCoeff_(1)
        {}

        //- Construct from mesh and data stream
        deviceLimitedSnGrad(const fvMesh& mesh, Istream& schemeData)
        :
            deviceSnGradScheme<Type>(mesh),
            correctedScheme_(lookupCorrectedScheme(schemeData))
        {
            if (limitCoeff_ < 0 || limitCoeff_ > 1)
            {
                FatalIOErrorInFunction(schemeData)
                    << "limitCoeff is specified as " << limitCoeff_
                    << " but should be >= 0 && <= 1"
                    << exit(FatalIOError);
            }
        }


    //- Destructor
    virtual ~deviceLimitedSnGrad() = default;


    // Member Functions

        //- Return the interpolation weighting factors for the given field
        virtual const deviceSurfaceScalarField& deltaCoeffs
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& vf
        ) const
        {
            return vf.mesh().nonOrthoDeltaCoeffs();
        }

        //- Return true if this scheme uses an explicit correction
        virtual bool corrected() const noexcept
        {
            return true;
        }

        //- Return the explicit correction to the deviceLimitedSnGrad
        //- for the given field
        virtual tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
        correction(const deviceGeometricField<Type, fvPatchField, volMesh>&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceLimitedSnGrad.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
