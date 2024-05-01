/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

\*---------------------------------------------------------------------------*/

#include "deviceEulerDdtScheme.H"
#include "deviceFvMatrix.H"
#include "deviceGeometricField.H"
#include "kernels.H"
#include "deviceField.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
tmp<deviceFvMatrix<Type>>
deviceEulerDdtScheme<Type>::fvmDdt
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
)
{
    tmp<deviceFvMatrix<Type>> tfvm
    (
        new deviceFvMatrix<Type>
        (
            vf
        )
    );

    deviceFvMatrix<Type>& fvm = tfvm.ref();

    scalar rDeltaT = 1.0/mesh().time().deltaTValue();

    // missing old time cell volumes if the mesh is moving
    const label nComps = pTraits<Type>::nComponents;
    const double* Vsc = vf.mesh().V().cdata();
    const double* vfold = reinterpret_cast<const double*>(vf.oldTime().internalField().cdata());
    double* diag = fvm.diag().data();
    double* source = reinterpret_cast<double*>(fvm.source().data());
    for(int celli=0; celli < vf.mesh().nCells(); ++celli)
    {
        const double rDeltaTxVsc = rDeltaT * Vsc[celli];
        diag[celli] = rDeltaTxVsc;
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
                source[cmpt + celli*nComps] = rDeltaTxVsc * vfold[cmpt + celli*nComps];
        }
    }

    return tfvm;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template tmp<deviceFvScalarMatrix>
deviceEulerDdtScheme<scalar>::fvmDdt
(
    const deviceVolScalarField& vf
);

template tmp<deviceFvVectorMatrix>
deviceEulerDdtScheme<vector>::fvmDdt
(
    const deviceVolVectorField& vf
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //



