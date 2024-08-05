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

\*---------------------------------------------------------------------------*/

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

/* template<class Type>
Foam::zeroField
Foam::devicefvm::Su
(
    const Foam::zero,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    return zeroField();
} */


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::Su
(
    const Type& su,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    auto tmat = tmp<deviceFvMatrix<Type>>::New
    (
        fld
    );
    auto& mat = tmat.ref();

    // Initialize uniform field
    const tmp<deviceField<Type>> tsuField = tmp<deviceField<Type>>::New(fld.mesh().V().size(), su);
    const deviceField<Type>& suField = tsuField.cref();

    if (magSqr(su) > VSMALL)
    {
        mat.source() -= suField*fld.mesh().V();
    }

    return tmat;
}


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::Su
(
    const deviceField<Type>& su,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    auto tmat = tmp<deviceFvMatrix<Type>>::New
    (
        fld
    );
    auto& mat = tmat.ref();

    mat.source() -= su*fld.mesh().V();

    return tmat;
}


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::Su
(
    const tmp<deviceField<Type>>& tsu,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    tmp<deviceFvMatrix<Type>> tmat = devicefvm::Su(tsu(), fld);
    tsu.clear();
    return tmat;
}


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::Su
(
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tsu,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    tmp<deviceFvMatrix<Type>> tmat = devicefvm::Su(tsu().internalField(), fld);
    tsu.clear();
    return tmat;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

/* template<class Type>
Foam::zeroField
Foam::devicefvm::Sp
(
    const Foam::zero,
    const deviceGeometricField<Type, fvPatchField, volMesh>&
)
{
    return zeroField();
} */


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::Sp
(
    const scalar& sp,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    auto tmat = tmp<deviceFvMatrix<Type>>::New
    (
        fld
    );
    auto& mat = tmat.ref();

    // Initialize uniform field
    const tmp<deviceField<scalar>> tspField = tmp<deviceField<scalar>>::New(fld.mesh().V().size(), sp);
    const deviceField<scalar>& spField = tspField.cref();

    if (mag(sp) > ROOTVSMALL)
    {
        mat.diag() += spField*fld.mesh().V();
    }

    return tmat;
}


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::Sp
(
    const deviceField<scalar>& sp,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    auto tmat = tmp<deviceFvMatrix<Type>>::New
    (
        fld
    );
    auto& mat = tmat.ref();

    mat.diag() += sp*fld.mesh().V();

    return tmat;
}


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::Sp
(
    const tmp<deviceField<scalar>>& tsp,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    tmp<deviceFvMatrix<Type>> tmat = devicefvm::Sp(tsp(), fld);
    tsp.clear();
    return tmat;
}


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::Sp
(
    const Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>>& tsp,
    const Foam::deviceGeometricField<Type, Foam::fvPatchField, Foam::volMesh>& fld
)
{
    tmp<deviceFvMatrix<Type>> tmat = devicefvm::Sp(tsp().internalField(), fld);
    tsp.clear();
    return tmat;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

/* template<class Type>
Foam::zeroField
Foam::devicefvm::SuSp
(
    const Foam::zero,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    return zeroField();
} */


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::SuSp
(
    const scalar& susp,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    auto tmat = tmp<deviceFvMatrix<Type>>::New
    (
        fld
    );
    auto& mat = tmat.ref();

    // Initialize uniform field
    const tmp<deviceField<scalar>> tsuspField = tmp<deviceField<scalar>>::New(fld.mesh().V().size(), susp);
    const deviceField<scalar>& suspField = tsuspField.cref();

    if (susp > ROOTVSMALL)
    {
        mat.diag() += suspField*fld.mesh().V();
    }
    else if (susp < -ROOTVSMALL)
    {
        // Do first multiplication
        const tmp<deviceField<Type>> tfldSuspField = fld.internalField()*suspField;
        const deviceField<Type>& fldSuspField = tfldSuspField.cref();

        mat.source() -= fldSuspField*fld.mesh().V();
    }

    return tmat;
}


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::SuSp
(
    const deviceField<scalar>& susp,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    auto tmat = tmp<deviceFvMatrix<Type>>::New
    (
        fld
    );
    auto& mat = tmat.ref();

    // Larger value between susp and zero
    const tmp<deviceField<scalar>> tsuspMax = max(susp, scalar(0));
    const deviceField<scalar>& suspMax = tsuspMax.cref();

    mat.diag() += suspMax*fld.mesh().V();

    // Smaller value between susp and zero
    const tmp<deviceField<scalar>> tsuspMin = min(susp, scalar(0));
    const deviceField<scalar>& suspMin = tsuspMin.cref();

    // Do first multiplication
    const tmp<deviceField<Type>> tfldSuspField = fld.internalField()*suspMin;
    const deviceField<Type>& fldSuspField = tfldSuspField.cref();

    mat.source() -= fldSuspField*fld.mesh().V();

    return tmat;
}


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::SuSp
(
    const tmp<deviceField<scalar>>& tsusp,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    tmp<deviceFvMatrix<Type>> tmat = devicefvm::SuSp(tsusp(), fld);
    tsusp.clear();
    return tmat;
}


template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>>
Foam::devicefvm::SuSp
(
    const tmp<deviceVolScalarField>& tsusp,
    const deviceGeometricField<Type, fvPatchField, volMesh>& fld
)
{
    tmp<deviceFvMatrix<Type>> tmat = devicefvm::SuSp(tsusp().internalField(), fld);
    tsusp.clear();
    return tmat;
}


// ************************************************************************* //

