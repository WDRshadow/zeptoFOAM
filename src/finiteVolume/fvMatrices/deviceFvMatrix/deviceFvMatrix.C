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

#include "kernels.H"
#include "UPtrList.H"


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
Foam::deviceFvMatrix<deviceField, Type>::deviceFvMatrix
(
    const deviceVolumeField<deviceField, Type>& psi
)
:
    Foam::devicelduMatrix<deviceField>::devicelduMatrix(psi.mesh()),
    psi_(psi),
    source_(psi.internalField().size(), Zero),
    internalCoeffs_(psi.mesh().boundaryMesh().size()),
    boundaryCoeffs_(psi.mesh().boundaryMesh().size()),
    faceFluxCorrectionPtr_(nullptr)
{
    for(int patchi=0; patchi<psi.mesh().boundaryMesh().size(); ++patchi)
    {
        internalCoeffs_.set
        (
            patchi,
            new deviceField<Type>(psi.mesh().boundaryMesh()[patchi].size(), Zero)
        );
        boundaryCoeffs_.set
        (
            patchi,
            new deviceField<Type>(psi.mesh().boundaryMesh()[patchi].size(), Zero)
        );
    }
}

template<template<class> class deviceField, class Type>
Foam::deviceFvMatrix<deviceField, Type>::deviceFvMatrix
(
    const deviceFvMatrix<deviceField, Type>& mat
)
:
    Foam::devicelduMatrix<deviceField>::devicelduMatrix(mat),
    psi_(mat.psi_),
    source_(mat.source_),
    internalCoeffs_(mat.internalCoeffs_),
    boundaryCoeffs_(mat.boundaryCoeffs_),
    faceFluxCorrectionPtr_(mat.faceFluxCorrectionPtr_)
{
}

template<template<class> class deviceField, class Type>
Foam::deviceFvMatrix<deviceField, Type>::deviceFvMatrix
(
    const tmp<deviceFvMatrix<deviceField, Type>>& tmat
)
:
    Foam::devicelduMatrix<deviceField>::devicelduMatrix(tmat.constCast(), tmat.movable()),
    psi_(tmat().psi_),
    source_(tmat.constCast().source_, tmat.movable()),
    internalCoeffs_(tmat.constCast().internalCoeffs_, tmat.movable()),
    boundaryCoeffs_(tmat.constCast().boundaryCoeffs_, tmat.movable()),
    faceFluxCorrectionPtr_(tmat().faceFluxCorrectionPtr_)
{
}

// * * * * * * * * * * * * * * * Destructor * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
Foam::deviceFvMatrix<deviceField, Type>::~deviceFvMatrix()
{
}


// * * * * * * * * * * * * * * Member functions  * * * * * * * * * * * * * * * //



template<template<class> class deviceField, class Type>
Foam::SolverPerformance<Type> Foam::deviceFvMatrix<deviceField, Type>::solve(const dictionary& solverControls)
{
    const int logLevel =
        solverControls.getOrDefault<int>
        (
            "log",
            SolverPerformance<Type>::debug
        );

    auto& psi = const_cast<deviceVolumeField<deviceField, Type>&>(psi_);

    SolverPerformance<Type> solverPerfVec
    (
        "fvMatrix<Type>::solveSegregated",
        psi.name()
    );

    deviceField<scalar> saveDiag(this->diag());
    deviceField<Type> source(this->source());

    // At this point include the boundary source from the coupled boundaries.
    // This is corrected for the implicit part by updateMatrixInterfaces within
    // the component loop.
    addBoundarySource(source);


    for (direction cmpt=0; cmpt<pTraits<Type>::nComponents; ++cmpt)
    {
        solverPerformance solverPerf;

        addBoundaryDiag(this->diag(), cmpt);

        deviceField<scalar> psiCmpt(psi.internalField().component(cmpt).ref());
        deviceField<scalar> sourceCmpt(source.component(cmpt).ref());

        //TODO: missing global function
        // Can be probably splitted to perform some operations outside the for cycle
        const label len = boundaryCoeffs_.size();
        auto tmpBouCoeffsCmpt = tmp<FieldField<deviceField, scalar>>::New(len);
        for (label i=0; i<len; ++i)
        {
            tmpBouCoeffsCmpt.ref().set(i, deviceField<Type>::
                    NewCalculatedType(boundaryCoeffs_[i]).ref().component(cmpt).ptr());
            tmpBouCoeffsCmpt.ref()[i].component(cmpt).ref() = boundaryCoeffs_[i].component(cmpt).cref();
        }

        const label len2 = internalCoeffs_.size();
        auto tmpIntCoeffsCmpt = tmp<FieldField<deviceField, scalar>>::New(len2);
        for (label i=0; i<len2; ++i)
        {
            tmpIntCoeffsCmpt.ref().set(i, deviceField<Type>::
                    NewCalculatedType(internalCoeffs_[i]).ref().component(cmpt).ptr());
            tmpIntCoeffsCmpt.ref()[i].component(cmpt).ref() = internalCoeffs_[i].component(cmpt).cref();
        }

        FieldField<deviceField, scalar> bouCoeffsCmpt
        (
            tmpBouCoeffsCmpt
        );

        FieldField<deviceField, scalar> intCoeffsCmpt
        (
            tmpIntCoeffsCmpt
        );

        UPtrList<const devicelduInterfaceField<deviceField>> interfaces =
                psi.boundaryField().scalarInterfaces();

        // Use the initMatrixInterfaces and updateMatrixInterfaces to correct
        // bouCoeffsCmpt for the explicit part of the coupled boundary
        // conditions
        {
        //    //PrecisionAdaptor<solveScalar, scalar> sourceCmpt_ss(sourceCmpt);
        //    //ConstPrecisionAdaptor<solveScalar, scalar> psiCmpt_ss(psiCmpt);

            const label startRequest = UPstream::nRequests();

            this->initMatrixInterfaces
            (
                true,
                bouCoeffsCmpt,
                interfaces,
                psiCmpt,
                sourceCmpt,
                cmpt
            );

            this->updateMatrixInterfaces
            (
                true,
                bouCoeffsCmpt,
                interfaces,
                psiCmpt,
                sourceCmpt,
                cmpt,
                startRequest
            );
        }


        // Solver call
        solverPerf = devicelduMatrix<deviceField>::solver::New
        (
            psi.name() + pTraits<Type>::componentNames[cmpt],
            *this,
            bouCoeffsCmpt,
            intCoeffsCmpt,
            interfaces,
            solverControls
        )->solve(psiCmpt, sourceCmpt, cmpt);

        if (logLevel)
        {
            solverPerf.print(Info.masterStream(this->psi_.mesh().openFoamMesh().comm()));
        }

        solverPerfVec.replace(cmpt, solverPerf);
        solverPerfVec.solverName() = solverPerf.solverName();

        psi.internalField().replace(cmpt, psiCmpt);
        this->diag() = saveDiag;
    }

    psi.correctBoundaryConditions();

    return solverPerfVec;
}


template<template<class> class deviceField, class Type>
Foam::SolverPerformance<Type> Foam::deviceFvMatrix<deviceField, Type>::solve(const word& name)
{
    return this->solve(solverDict(name));
}


template<template<class> class deviceField, class Type>
Foam::SolverPerformance<Type> Foam::deviceFvMatrix<deviceField, Type>::solve()
{
    return this->solve(solverDict());
}


template<template<class> class deviceField, class Type>
const Foam::dictionary& Foam::deviceFvMatrix<deviceField, Type>::solverDict
(
    const word& name
) const
{
    return psi_.mesh().openFoamMesh().solverDict(name);
}


template<template<class> class deviceField, class Type>
const Foam::dictionary& Foam::deviceFvMatrix<deviceField, Type>::solverDict() const
{
    return psi_.volumeField().mesh().solverDict
    (
        psi_.volumeField().select
        (
#if OPENFOAM >= 2312
            psi_.volumeField().mesh().data().isFinalIteration()
#else
            psi_.volumeField().mesh().data::template getOrDefault<bool>
            (
                "finalIteration",
                false
            )
#endif
        )
    );
}


template<template<class> class deviceField, class Type>
Foam::tmp<deviceField<Foam::scalar>> Foam::deviceFvMatrix<deviceField, Type>::D() const
{
    tmp<deviceField<scalar>> tdiag
    (
        new deviceField<scalar>
        (
            this->diag()
        )
    );

    addCmptAvBoundaryDiag(tdiag.ref());
    return tdiag;
}


template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceVolumeField<deviceField, Foam::scalar>>
Foam::deviceFvMatrix<deviceField, Type>::A() const
{
    tmp<deviceVolumeField<deviceField, scalar>> tAphi
    (
        new deviceVolumeField<deviceField, scalar>
        (
            "A(" + psi_.name() + ')',
            psi_.mesh(),
            "zeroGradient"
        )
    );

    tAphi.ref().internalField() = D().ref() / psi_.mesh().V();
    tAphi.ref().correctBoundaryConditions();

    return tAphi;
}


template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceVolumeField<deviceField, Type>>
Foam::deviceFvMatrix<deviceField, Type>::H() const
{
    tmp<deviceVolumeField<deviceField, Type>> tHphi
    (
        new deviceVolumeField<deviceField, Type>
        (
            "H(" + psi_.name() + ')',
            psi_.mesh(),
            "zeroGradient"
        )
    );
    deviceVolumeField<deviceField, Type>& Hphi = tHphi.ref();

    // Loop over field components
    for (direction cmpt=0; cmpt<Type::nComponents; cmpt++)
    {
        deviceField<scalar> psiCmpt(psi_.internalField().component(cmpt));

        deviceField<scalar> boundaryDiagCmpt(psi_.internalField().size(), Zero);
        addBoundaryDiag(boundaryDiagCmpt, cmpt);
        boundaryDiagCmpt.negate();
        addCmptAvBoundaryDiag(boundaryDiagCmpt);

        Hphi.internalField().replace(cmpt, boundaryDiagCmpt*psiCmpt);
    }

    Hphi.internalField() += devicelduMatrix<deviceField>::H(psi_.internalField()).ref() + source_;
    addBoundarySource(Hphi.internalField());

    Hphi.internalField() /= psi_.mesh().V();
    Hphi.correctBoundaryConditions();

    typename Type::labelType validComponents
    (
        psi_.mesh().openFoamMesh().template validComponents<Type>()
    );

    for (direction cmpt=0; cmpt<Type::nComponents; cmpt++)
    {
        if (validComponents[cmpt] == -1)
        {
            Hphi.replace
            (
                cmpt,
                Zero
            );
        }
    }

    return tHphi;
}

template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceSurfaceField<deviceField, Type>>
Foam::deviceFvMatrix<deviceField, Type>::flux() const
{
    /* if (!psi_.mesh().fluxRequired(psi_.name()))
    {
        FatalErrorInFunction
            << "flux requested but " << psi_.name()
            << " not specified in the fluxRequired sub-dictionary"
               " of fvSchemes."
            << abort(FatalError);
    }*/

    /* if (nMatrices() > 1)
    {
        FatalErrorInFunction
            << "Flux requested but " << psi_.name()
            << " can't handle multiple fvMatrix."
            << abort(FatalError);
    }*/

    tmp<deviceSurfaceField<deviceField, Type>> tfieldFlux
    (
        new deviceSurfaceField<deviceField, Type>
        (
            "flux(" + psi_.name() + ')',
            psi_.mesh()
        )
    );

    auto& fieldFlux = tfieldFlux.ref();

    // fieldFlux.setOriented();

    for (direction cmpt=0; cmpt<pTraits<Type>::nComponents; cmpt++)
    {
        fieldFlux.internalField().replace
        (
            cmpt,
            devicelduMatrix<deviceField>::faceH(psi_.internalField().component(cmpt))
        );
    }

    FieldField<deviceField, Type> InternalContrib = internalCoeffs_;

    label numPatches = psi_.boundaryField().numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        InternalContrib[patchi] *= psi_.boundaryField()[patchi].patchInternalField();
            /* = cmptMultiply
            (
                InternalContrib[patchi],
                psi_.boundaryField()[patchi].patchInternalField()
            );*/
    }

    FieldField<deviceField, Type> NeighbourContrib = boundaryCoeffs_;

    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        if (psi_.boundaryField()[patchi].coupled())
        {
            NeighbourContrib[patchi] *= psi_.boundaryField()[patchi].patchNeighbourField();
                /* = cmptMultiply
                (
                    NeighbourContrib[patchi],
                    psi_.boundaryField()[patchi].patchNeighbourField()
                ); */
        }
    }

    // typename GeometricField<Type, fvsPatchField, surfaceMesh>::
    //    Boundary& ffbf = fieldFlux.boundaryFieldRef();

    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        fieldFlux.boundaryField()[patchi] = InternalContrib[patchi] - NeighbourContrib[patchi];
    }

    if (faceFluxCorrectionPtr_)
    {
        fieldFlux += *faceFluxCorrectionPtr_;
    }

    return tfieldFlux;
}

// * * * * * * * * * * * * * * * Members Operators  * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::operator+=(const deviceFvMatrix<deviceField, Type>& fvmv)
{
    internalCoeffs_ += fvmv.internalCoeffs_;
    boundaryCoeffs_ += fvmv.boundaryCoeffs_;
    source_ += fvmv.source_;
    devicelduMatrix<deviceField>::operator+=(fvmv);
}

template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::operator+=(const tmp<deviceFvMatrix<deviceField, Type>>& tfvmv)
{
    operator+=(tfvmv());
    tfvmv.clear();
}

template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::operator-=(const deviceFvMatrix<deviceField, Type>& fvmv)
{
    internalCoeffs_ -= fvmv.internalCoeffs_;
    boundaryCoeffs_ -= fvmv.boundaryCoeffs_;
    source_ -= fvmv.source_;
    devicelduMatrix<deviceField>::operator-=(fvmv);
}

template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::operator-=(const tmp<deviceFvMatrix<deviceField, Type>>& tfvmv)
{
    operator-=(tfvmv());
    tfvmv.clear();
}

// * * * * * * * * * * * * * * * Global Operators  * * * * * * * * * * * * * //

//- Solve returning the solution statistics given convergence tolerance,
//- deleting temporary matrix after solution.
//  Uses solver controls from fvSolution
template<template<class> class deviceField, class Type>
Foam::SolverPerformance<Type> Foam::solve
(
    const tmp<deviceFvMatrix<deviceField, Type>>& tmat
)
{
    SolverPerformance<Type> solverPerf(tmat.constCast().solve());

    tmat.clear();

    return solverPerf;
}

template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceFvMatrix<deviceField, Type>> Foam::operator+
(
    const tmp<deviceFvMatrix<deviceField, Type>>& tA,
    const tmp<deviceFvMatrix<deviceField, Type>>& tB
)
{
    // checkMethod(tA(), tB(), "+");
    tmp<deviceFvMatrix<deviceField, Type>> tC(tA.ptr());
    tC.ref() += tB();
    tB.clear();
    return tC;
}

template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceFvMatrix<deviceField, Type>> Foam::operator-
(
    const tmp<deviceFvMatrix<deviceField, Type>>& tA,
    const tmp<deviceFvMatrix<deviceField, Type>>& tB
)
{
    // checkMethod(tA(), tB(), "+");
    tmp<deviceFvMatrix<deviceField, Type>> tC(tA.ptr());
    tC.ref() -= tB();
    tB.clear();
    return tC;
}

template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceFvMatrix<deviceField, Type>> Foam::operator==
(
    const tmp<deviceFvMatrix<deviceField, Type>>& tA,
    const tmp<deviceVolumeField<deviceField, Type>>& tb
)
{
    // checkMethod(tA(), tb(), "+");
    tmp<deviceFvMatrix<deviceField, Type>> tC(tA.ptr());
    tC.ref().source() += tb().internalField() * tb().mesh().V();
    tb.clear();
    return tC;
}

template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceFvMatrix<deviceField, Type>> Foam::operator==
(
    const deviceFvMatrix<deviceField, Type>& tA,
    const tmp<deviceVolumeField<deviceField, Type>>& tb
)
{
    // checkMethod(tA(), tb(), "+");
    tmp<deviceFvMatrix<deviceField, Type>> tC = tmp<deviceFvMatrix<deviceField, Type>>::New(tA);
    tC.ref().source() += tb().internalField() * tb().mesh().V();
    tb.clear();
    return tC;
}
