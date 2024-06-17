/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2022 OpenCFD Ltd.
    Copyright (C) 2023-2024 CINECA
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
    Foam::deviceNutUSpaldingWallFunction

Group
    grpWallFunctions

Description
    This boundary condition provides a wall function for the turbulent
    viscosity (i.e. \c nut) based on velocity (i.e. \c U). Using Spalding's
    law gives a continuous \c nut profile to the wall.

    \f[
        y^+ = u^+ + \frac{1}{E} \left[exp(\kappa u^+) - 1 - \kappa u^+\,
            - 0.5 (\kappa u^+)^2 - \frac{1}{6} (\kappa u^+)^3\right]
    \f]

    where
    \vartable
      y^+     | Wall-normal height of a cell centre in wall units
      u^+     | Velocity at \f$y^+\f$ in wall units
      \kappa  | von Karman constant
    \endvartable

Usage
    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        // Mandatory entries
        type            nutUSpaldingWallFunction;

        // Optional entries
        maxIter         10;
        tolerance       0.0001;

        // Inherited entries
        ...
    }
    \endverbatim

    where the entries mean:
    \table
      Property  | Description                         | Type   | Reqd | Deflt
      type      | Type name: nutUSpaldingWallFunction | word   | yes  | -
      maxIter   | Number of Newton-Raphson iterations | label  | no   | 10
      tolerance | Convergence tolerance               | scalar | no   | 0.0001
    \endtable

    The inherited entries are elaborated in:
      - \link deviceNutUSpaldingWallFunction.H \endlink

Note
  - Suffers from non-exact restart since \c correctNut() (called through
    \c turbulence->validate) returns a slightly different value every time
    it is called. This is since the seed for the Newton-Raphson iteration
    uses the current value of \c *this (\c =nut ).
  - This can be avoided by overriding the tolerance. This also switches on
    a pre-detection whether the current nut already satisfies the turbulence
    conditions and if so does not change it at all. This means that the nut
    only changes if it 'has really changed'. This probably should be used with
    a tight tolerance, to make sure to kick every iteration, e.g.
        maxIter     100;
        tolerance   1e-7;

SourceFiles
    deviceNutUSpaldingWallFunction.C

\*---------------------------------------------------------------------------*/

#ifndef deviceNutUSpaldingWallFunction_H
#define deviceNutUSpaldingWallFunction_H

#include "deviceNutWallFunction.H"
#include "deviceNutUSpaldingWallFunctionExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
          Class deviceNutUSpaldingWallFunction Declaration
\*---------------------------------------------------------------------------*/

class deviceNutUSpaldingWallFunction
:
    public deviceNutWallFunction
{
protected:

    // Executor associated with deviceNutUSpaldingWallFunction. (CPU, GPU, openMP, etc.)
    static deviceNutUSpaldingWallFunctionExecutor exec_;

    // Protected Data

        //- Max iterations in calcNut
        const label maxIter_;

        //- Convergence tolerance
        const scalar tolerance_;

        //- Uncomment in case of intrumentation
        //mutable uint64_t invocations_;
        //mutable uint64_t nontrivial_;
        //mutable uint64_t nonconvergence_;
        //mutable uint64_t iterations_;


    // Protected Member Functions

        //- Calculate the turbulent viscosity
        virtual tmp<deviceField<scalar>> calcNut() const;

        //- Calculate the friction velocity
        tmp<deviceField<scalar>> calcUTau(const deviceField<scalar>& magGradU) const;

        //- Calculate the friction velocity and number of iterations for
        //- convergence
        tmp<deviceField<scalar>> calcUTau
        (
            const deviceField<scalar>& magGradU,
            const label maxIter,
            deviceField<scalar>& err
        ) const;

        //- Write local wall function variables
        // void writeLocalEntries(Ostream&) const;


public:

    //- Runtime type information
    // TypeName("nutUSpaldingWallFunction");


    // Constructors

        //- Construct from patch and internal field
        deviceNutUSpaldingWallFunction
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
            const word& type = "unknown",
            const scalar* srcData = nullptr
        );

        //- Construct from patch and internal field
        deviceNutUSpaldingWallFunction
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
            const word& type,
            const scalar value
        );

        //- Construct from patch, internal field and dictionary
        /* deviceNutUSpaldingWallFunction
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
            const dictionary& dict
        ); */

        //- Construct by mapping given
        //- deviceNutUSpaldingWallFunction
        //- onto a new patch
        /* deviceNutUSpaldingWallFunction
        (
            const deviceNutUSpaldingWallFunction& patchField,
            const devicePatch& boundaryMeshPatch,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
            const fvPatchFieldMapper& mapper
        ); */

        //- Construct as copy
        deviceNutUSpaldingWallFunction
        (
            const deviceNutUSpaldingWallFunction&
        );

        //- Construct and return a clone
        virtual tmp<devicePatchField<scalar>> clone() const
        {
            return tmp<devicePatchField<scalar>>
            (
                new deviceNutUSpaldingWallFunction(*this)
            );
        }

        //- Construct as copy setting internal field reference
        /* deviceNutUSpaldingWallFunction
        (
            const deviceNutUSpaldingWallFunction& wfpsf,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
        ); */

        //- Construct and return a clone setting internal field reference
        /* virtual tmp<devicePatchField<scalar>> clone
        (
            const deviceField<scalar>& internalField
        ) const
        {
            return tmp<devicePatchField<scalar>>
            (
                new deviceNutUSpaldingWallFunction(*this, internalField)
            );
        } */


    //- Destructor
    virtual ~deviceNutUSpaldingWallFunction();


    // Member Functions

        // Evaluation

            //- Calculate and return the yPlus at the boundary
            // virtual tmp<deviceField<scalar>> yPlus() const;


        // I-O

            //- Write
            // virtual void write(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
