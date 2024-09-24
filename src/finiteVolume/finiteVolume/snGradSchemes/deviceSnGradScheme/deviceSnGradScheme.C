/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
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

\*---------------------------------------------------------------------------*/

#include "fv.H"
#include "deviceSnGradScheme.H"
#include "deviceGeometricField.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

#ifdef have_cuda
template<class Type>deviceSnGradSchemeExecutor deviceSnGradScheme<Type>::exec_ = cudaSnGradSchemeExecutor();
#else
template<class Type>deviceSnGradSchemeExecutor deviceSnGradScheme<Type>::exec_ = cpuSnGradSchemeExecutor();
#endif

// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

template<class Type>
tmp<deviceSnGradScheme<Type>> deviceSnGradScheme<Type>::New
(
    const fvMesh& mesh,
    Istream& schemeData
)
{
    if (fv::debug)
    {
        InfoInFunction << "Constructing SnGradScheme<Type>" << endl;
    }

    if (schemeData.eof())
    {
        FatalIOErrorInFunction(schemeData)
            << "Discretisation scheme not specified"
            << nl << nl
            << "Valid schemes are :" << nl
            << MeshConstructorTablePtr_->sortedToc()
            << exit(FatalIOError);
    }

    const word schemeName(schemeData);

    auto* ctorPtr = MeshConstructorTable(schemeName);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            schemeData,
            "discretisation",
            schemeName,
            *MeshConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(mesh, schemeData);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceSnGradScheme<Type>::snGrad
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    const deviceSurfaceScalarField& tdeltaCoeffs,
    const word& snGradName
)
{
    // const fvMesh& mesh = vf.mesh();

    // construct GeometricField<Type, fvsPatchField, surfaceMesh>
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tsf
    (
       new deviceGeometricField<Type, fvsPatchField, surfaceMesh>
        (
            vf.name(),
            vf.mesh()
        )
    );

    deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf = tsf.ref();
    // ssf.setOriented();

    // set reference to difference factors array
    const deviceField<scalar>& deltaCoeffs = tdeltaCoeffs.internalField();

    // owner/neighbour addressing
    const deviceList<label>& owner = vf.mesh().owner();
    const deviceList<label>& neighbour = vf.mesh().neighbour();

    // Internal field references
    const deviceField<Type>& vfi = vf.internalField();
    deviceField<Type>& ssfi = ssf.internalField();

    const label nInternalFaces = ssf.internalField().size();

    std::visit
    (
        [
            nInternalFaces,
            &owner,
            &neighbour,
            &deltaCoeffs,
            &vfi,
            &ssfi
        ]
        (const auto& exec)
        {
            exec.template snGradInternalFieldExecutor<Type>
            (
                nInternalFaces,
                owner,
                neighbour,
                deltaCoeffs,
                vfi,
                ssfi
            );
        },
        exec_
    );

    deviceBoundaryField<Type,
        GeometricBoundaryField<Type, fvsPatchField, surfaceMesh>>& ssfbf = ssf.boundaryField();

    for (label patchi = 0; patchi < vf.boundaryField().numPatches(); ++patchi)
    {
        const devicePatchField<Type>& pvf = vf.boundaryField()[patchi];

        if (pvf.coupled())
        {
            // ssfbf[patchi] = pvf.snGrad(tdeltaCoeffs.boundaryField()[patchi]);
            ssfbf[patchi] = pvf.snGrad(); // TODO: snGrad accepting deltaCoeffs as input
        }
        else
        {
            ssfbf[patchi] = pvf.snGrad();
        }
    }

    return tsf;
}


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceSnGradScheme<Type>::sndGrad
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    const word& sndGradName
)
{
    return snGrad(vf, vf.mesh().deltaCoeffs(), sndGradName);
}


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceSnGradScheme<Type>::snGrad
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tsf
    (
        snGrad(vf, deltaCoeffs(vf))
    );

    if (corrected())
    {
        tsf.ref() += correction(vf);
    }

    return tsf;
}


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceSnGradScheme<Type>::snGrad
(
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvf
) const
{
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tsf
    (
        snGrad(tvf())
    );

    tsf.clear();
    return tsf;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// ************************************************************************* //
