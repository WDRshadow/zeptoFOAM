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

#include "deviceBackwardDdtScheme.H"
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
deviceBackwardDdtScheme<Type>::fvmDdt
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

    scalar deltaT = deltaT_();
    scalar deltaT0 = deltaT0_(vf);

    const scalar coefft   = 1 + deltaT/(deltaT + deltaT0);
    const scalar coefft00 = deltaT*deltaT/(deltaT0*(deltaT + deltaT0));
    const scalar coefft0  = coefft + coefft00;

    // missing old time cell volumes if the mesh is moving
    const label nComps = pTraits<Type>::nComponents;
    const double* Vsc = vf.mesh().V().cdata();
    const double* vf0 = reinterpret_cast<const double*>(vf.oldTime().internalField().cdata());
    const double* vf00 = reinterpret_cast<const double*>(vf.oldTime().oldTime().internalField().cdata());
    double* diag = fvm.diag().data();
    double* source = reinterpret_cast<double*>(fvm.source().data());
    for(int celli=0; celli < vf.mesh().nCells(); ++celli)
    {
        const double rDeltaTxVsc = rDeltaT * Vsc[celli];
        diag[celli] = coefft*rDeltaTxVsc;
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
                source[cmpt + celli*nComps] = rDeltaTxVsc * (vf0[cmpt + celli*nComps]*coefft0 -
                        vf00[cmpt+celli*nComps]*coefft00);
        }
    }

    return tfvm;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template tmp<deviceFvScalarMatrix>
deviceBackwardDdtScheme<scalar>::fvmDdt
(
    const deviceVolScalarField& vf
);

template tmp<deviceFvVectorMatrix>
deviceBackwardDdtScheme<vector>::fvmDdt
(
    const deviceVolVectorField& vf
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //



