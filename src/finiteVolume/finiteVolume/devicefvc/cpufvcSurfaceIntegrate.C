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

\*---------------------------------------------------------------------------*/

#include "devicefvcSurfaceIntegrate.H"
#include "fvMesh.H"
#include "extrapolatedCalculatedFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvc
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
void surfaceIntegrate
(
    deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf
)
{
    const label nComps = pTraits<Type>::nComponents;
    const label* owner = vf.mesh().owner().cdata();
    const label* neighbour = vf.mesh().neighbour().cdata();
    const label nFaces = vf.mesh().nInternalFaces(); //vf.mesh().owner().size();
    double* ivf = reinterpret_cast<double*>(vf.internalField().data());
    const double* issf = reinterpret_cast<const double*>(ssf.internalField().cdata());

    for (label facei=0; facei<nFaces; ++facei)
    {
        for(int cmpt=0; cmpt<nComps; cmpt++)
        {
            ivf[owner[facei]*nComps + cmpt] += issf[facei*nComps + cmpt];
            ivf[neighbour[facei]*nComps + cmpt] -= issf[facei*nComps + cmpt];
        }
    }

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        const label beginFace = vf.mesh().boundaryMesh()[patchi].begin();
        const label endFace = vf.mesh().boundaryMesh()[patchi].end();

        const double* bssf = reinterpret_cast<const double*>(ssf.boundaryField()[patchi].cdata());

        for(label facei=beginFace; facei<endFace; ++facei)
        {
            for(int cmpt=0; cmpt<nComps; cmpt++)
            {
                label iLocFace = facei - beginFace;
                ivf[owner[facei]*nComps + cmpt] += bssf[iLocFace*nComps + cmpt];
            }
        }
    }

    // We use V() instead of Vsc()
    vf /= vf.mesh().V();
}


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makedevicefvcSurfaceIntegrate(Type)                             \
template void                                                           \
surfaceIntegrate                                                        \
(                                                                       \
    deviceGeometricField<Type, fvPatchField, volMesh>& vf,                                        \
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf                                 \
);

makedevicefvcSurfaceIntegrate(scalar)
makedevicefvcSurfaceIntegrate(vector)
makedevicefvcSurfaceIntegrate(tensor)


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
