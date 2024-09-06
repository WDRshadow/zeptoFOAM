/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2023 OpenCFD Ltd.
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

#include "UPtrList.H"

#ifdef have_cuda
template<class Type>Foam::deviceFvMatrixExecutor Foam::deviceFvMatrix<Type>::exec_ = cudaFvMatrixExecutor();
#else
template<class Type>Foam::deviceFvMatrixExecutor Foam::deviceFvMatrix<Type>::exec_ = cpuFvMatrixExecutor();
#endif

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::deviceFvMatrix<Type>::deviceFvMatrix
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& psi
)
:
    Foam::devicelduMatrix::devicelduMatrix(psi.mesh()),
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
    deviceGeometricField<Type, fvPatchField, volMesh>& psiRef = this->psi();
    psiRef.boundaryField().updateCoeffs();
}

template<class Type>
Foam::deviceFvMatrix<Type>::deviceFvMatrix
(
    const deviceFvMatrix<Type>& mat
)
:
    Foam::devicelduMatrix::devicelduMatrix(mat),
    psi_(mat.psi_),
    source_(mat.source_),
    internalCoeffs_(mat.internalCoeffs_),
    boundaryCoeffs_(mat.boundaryCoeffs_),
    faceFluxCorrectionPtr_(nullptr)
{
    if (mat.faceFluxCorrectionPtr_)
    {
        faceFluxCorrectionPtr_ =  new
            deviceGeometricField<Type, fvsPatchField, surfaceMesh>
            (
                *(mat.faceFluxCorrectionPtr_)
            );
    }
}

template<class Type>
Foam::deviceFvMatrix<Type>::deviceFvMatrix
(
    const tmp<deviceFvMatrix<Type>>& tmat
)
:
    Foam::devicelduMatrix::devicelduMatrix(tmat.constCast(), tmat.movable()),
    psi_(tmat().psi_),
    source_(tmat.constCast().source_, tmat.movable()),
    internalCoeffs_(tmat.constCast().internalCoeffs_, tmat.movable()),
    boundaryCoeffs_(tmat.constCast().boundaryCoeffs_, tmat.movable()),
    faceFluxCorrectionPtr_(nullptr)
{
    if (tmat().faceFluxCorrectionPtr_)
    {
        if (tmat.movable())
        {
            faceFluxCorrectionPtr_ = tmat().faceFluxCorrectionPtr_;
            tmat().faceFluxCorrectionPtr_ = nullptr;
        }
        else
        {
            faceFluxCorrectionPtr_ =  new
                deviceGeometricField<Type, fvsPatchField, surfaceMesh>
                (
                    *(tmat().faceFluxCorrectionPtr_)
                );
        }
    }
    tmat.clear();
}

// * * * * * * * * * * * * * * * Destructor * * * * * * * * * * * * * * * * * //

template<class Type>
Foam::deviceFvMatrix<Type>::~deviceFvMatrix()
{
    if (faceFluxCorrectionPtr_)
    {
        delete faceFluxCorrectionPtr_;
    }
}


// * * * * * * * * * * * * * * Member functions  * * * * * * * * * * * * * * * //



template<class Type>
Foam::SolverPerformance<Type> Foam::deviceFvMatrix<Type>::solve(const dictionary& solverControls)
{
    const int logLevel =
        solverControls.getOrDefault<int>
        (
            "log",
            SolverPerformance<Type>::debug
        );

    auto& psi = const_cast<deviceGeometricField<Type, fvPatchField, volMesh>&>(psi_);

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
            tmpBouCoeffsCmpt.ref()[i] = boundaryCoeffs_[i].component(cmpt).cref();
        }

        const label len2 = internalCoeffs_.size();
        auto tmpIntCoeffsCmpt = tmp<FieldField<deviceField, scalar>>::New(len2);
        for (label i=0; i<len2; ++i)
        {
            tmpIntCoeffsCmpt.ref().set(i, deviceField<Type>::
                    NewCalculatedType(internalCoeffs_[i]).ref().component(cmpt).ptr());
            tmpIntCoeffsCmpt.ref()[i] = internalCoeffs_[i].component(cmpt).cref();
        }

        FieldField<deviceField, scalar> bouCoeffsCmpt
        (
            tmpBouCoeffsCmpt
        );

        FieldField<deviceField, scalar> intCoeffsCmpt
        (
            tmpIntCoeffsCmpt
        );

        UPtrList<const devicelduInterfaceField> interfaces =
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
        solverPerf = devicelduMatrix::solver::New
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


template<class Type>
Foam::SolverPerformance<Type> Foam::deviceFvMatrix<Type>::solve(const word& name)
{
    return this->solve(solverDict(name));
}


template<class Type>
Foam::SolverPerformance<Type> Foam::deviceFvMatrix<Type>::solve()
{
    return this->solve(solverDict());
}


template<class Type>
const Foam::dictionary& Foam::deviceFvMatrix<Type>::solverDict
(
    const word& name
) const
{
    return psi_.mesh().openFoamMesh().solverDict(name);
}


template<class Type>
const Foam::dictionary& Foam::deviceFvMatrix<Type>::solverDict() const
{
    return psi_.geometricField().mesh().solverDict
    (
        psi_.geometricField().select
        (
#if OPENFOAM >= 2312
            psi_.geometricField().mesh().data().isFinalIteration()
#else
            psi_.geometricField().mesh().data::template getOrDefault<bool>
            (
                "finalIteration",
                false
            )
#endif
        )
    );
}

template<class Type>
void Foam::deviceFvMatrix<Type>::relax(const scalar alpha)
{
    if (alpha <= 0)
    {
        return;
    }

    // DebugInFunction
    //     << "Relaxing " << psi_.name() << " by " << alpha << endl;

    deviceField<Type>& S = source();
    deviceField<scalar>& D = diag();

    // Store the current unrelaxed diagonal for use in updating the source
    deviceField<scalar> D0(D);

    // Calculate the sum-mag off-diagonal from the interior faces
    deviceField<scalar> sumOff(D.size(), Zero);
    sumMagOffDiag(sumOff);

    // Handle the boundary contributions to the diagonal
    const deviceField<label>& owner = psi_.mesh().owner();
    label numPatches = psi_.boundaryField().numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        const devicePatchField<Type>& ptf = psi_.boundaryField()[patchi];
        const label beginFace = psi_.mesh().boundaryMesh()[patchi].begin();

        if (ptf.size())
        {
            const deviceField<label>& owner = psi_.mesh().owner();
            deviceField<Type>& iCoeffs = internalCoeffs_[patchi];

            if (ptf.coupled())
            {
                const deviceField<Type>& pCoeffs = boundaryCoeffs_[patchi];

                // For coupled boundaries add the diagonal and
                // off-diagonal contributions
                std::visit
                (
                    [beginFace, &owner, &iCoeffs, &pCoeffs, &D, &sumOff](const auto& exec)
                    {
                        exec.template coupledPatchRelax<Type>(beginFace, owner, iCoeffs, pCoeffs, D, sumOff);
                    },
                    exec_
                );
            }
            else
            {
                // For non-coupled boundaries add the maximum magnitude diagonal
                // contribution to ensure stability
                std::visit
                (
                    [beginFace, &owner, &iCoeffs, &D](const auto& exec)
                    {
                        exec.template nonCoupledPatchRelax<Type>(beginFace, owner, iCoeffs, D);
                    },
                    exec_
                );
            }
        }
    }

    /* if (debug)
    {
        // Calculate amount of non-dominance.
        label nNon = 0;
        scalar maxNon = 0.0;
        scalar sumNon = 0.0;
        forAll(D, celli)
        {
            scalar d = (sumOff[celli] - D[celli])/mag(D[celli]);

            if (d > 0)
            {
                nNon++;
                maxNon = max(maxNon, d);
                sumNon += d;
            }
        }

        reduce(nNon, sumOp<label>(), UPstream::msgType(), psi_.mesh().comm());
        reduce
        (
            maxNon,
            maxOp<scalar>(),
            UPstream::msgType(),
            psi_.mesh().comm()
        );
        reduce
        (
            sumNon,
            sumOp<scalar>(),
            UPstream::msgType(),
            psi_.mesh().comm()
        );
        sumNon /= returnReduce
        (
            D.size(),
            sumOp<label>(),
            UPstream::msgType(),
            psi_.mesh().comm()
        );

        InfoInFunction
            << "Matrix dominance test for " << psi_.name() << nl
            << "    number of non-dominant cells   : " << nNon << nl
            << "    maximum relative non-dominance : " << maxNon << nl
            << "    average relative non-dominance : " << sumNon << nl
            << endl;
    } */


    // Ensure the matrix is diagonally dominant...
    // Assumes that the central coefficient is positive and ensures it is
    std::visit
    (
        [&sumOff, &D](const auto& exec)
        {
            exec.diagRelax(sumOff, D);
        },
        exec_
    );

    // ... then relax
    D /= alpha;

    // Now remove the diagonal contribution from coupled boundaries
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        const devicePatchField<Type>& ptf = psi_.boundaryField()[patchi];
        const label beginFace = psi_.mesh().boundaryMesh()[patchi].begin();

        if (ptf.size())
        {
            const deviceField<label>& owner = psi_.mesh().owner();
            deviceField<Type>& iCoeffs = internalCoeffs_[patchi];

            if (ptf.coupled())
            {
                std::visit
                (
                    [beginFace, &owner, &iCoeffs, &D](const auto& exec)
                    {
                        exec.template coupledPatchUnrelax<Type>(beginFace, owner, iCoeffs, D);
                    },
                    exec_
                );
            }
            else
            {
                std::visit
                (
                    [beginFace, &owner, &iCoeffs, &D](const auto& exec)
                    {
                        exec.template nonCoupledPatchUnrelax<Type>(beginFace, owner, iCoeffs, D);
                    },
                    exec_
                );
            }
        }
    }

    // Finally add the relaxation contribution to the source.
    S += psi_.internalField() * (D - D0);
}

template<class Type>
void Foam::deviceFvMatrix<Type>::relax()
{
    word name = psi_.geometricField().select
    (
#if OPENFOAM >= 2312
        psi_.geometricField().mesh().data().isFinalIteration()
#else
        psi_.geometricField().mesh().data::template getOrDefault<bool>
        (
            "finalIteration",
            false
        )
#endif
    );

    scalar relaxCoeff = 0;

#if OPENFOAM >= 2312
    if (psi_.geometricField().mesh().relaxEquation(name, relaxCoeff))
    {
        relax(relaxCoeff);
    }
#else
    if (psi_.geometricField().mesh().relaxEquation(name))
    {
        relax(psi_.geometricField().mesh().equationRelaxationFactor(name));
    }
#endif
}

template<class Type>
void Foam::deviceFvMatrix<Type>::boundaryManipulate
(
    deviceBoundaryField<Type, GeometricBoundaryField<Type, fvPatchField, volMesh>>& bFields
)
{
    for(label patchi=0; patchi<bFields.numPatches(); ++patchi)
    {
        bFields[patchi].manipulateMatrix(*this);
    }
}

template<class Type>
Foam::tmp<Foam::deviceField<Foam::scalar>> Foam::deviceFvMatrix<Type>::D() const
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


template<class Type>
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>>
Foam::deviceFvMatrix<Type>::A() const
{
    tmp<deviceVolScalarField> tAphi
    (
        new deviceVolScalarField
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


template<class Type>
Foam::tmp<Foam::deviceGeometricField<Type, Foam::fvPatchField, Foam::volMesh>>
Foam::deviceFvMatrix<Type>::H() const
{
    tmp<deviceGeometricField<Type, fvPatchField, volMesh>> tHphi
    (
        new deviceGeometricField<Type, fvPatchField, volMesh>
        (
            "H(" + psi_.name() + ')',
            psi_.mesh(),
            "zeroGradient"
        )
    );
    deviceGeometricField<Type, fvPatchField, volMesh>& Hphi = tHphi.ref();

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

    Hphi.internalField() += devicelduMatrix::H(psi_.internalField()).ref() + source_;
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

template<class Type>
Foam::tmp<Foam::deviceVolScalarField> Foam::deviceFvMatrix<Type>::H1() const
{
    auto tH1 = tmp<deviceVolScalarField>::New
    (
        "H(1)",
        psi_.mesh(),
        "zeroGradient"
    );
    auto& H1_ = tH1.ref();

    H1_.internalField() = devicelduMatrix::H1();

    for (label patchi = 0; patchi < psi_.boundaryField().numPatches(); ++patchi)
    {
        const devicePatchField<Type>& ptf = psi_.boundaryField()[patchi];

        if (ptf.coupled() && ptf.size())
        {
            const auto tpf = boundaryCoeffs_[patchi].component(0);
            const auto& pf = tpf.ref();

            const label beginFace = psi_.mesh().boundaryMesh()[patchi].begin();
            label nPatchFaces = psi_.mesh().boundaryMesh()[patchi].size();
            const deviceField<label>& owner = psi_.mesh().owner();
            deviceField<scalar>& intf = H1_.internalField();

            if (nPatchFaces != pf.size())
            {
                FatalErrorInFunction
                    << "addressing (" << nPatchFaces
                    << ") and field (" << pf.size() << ") are different sizes" << endl
                    << abort(FatalError);
            }

            std::visit
            (
                [
                    beginFace,
                    nPatchFaces,
                    &owner,
                    &pf,
                    &intf
                ]
                (const auto& exec)
                {
                    exec.addToInternalField
                    (
                        beginFace,
                        nPatchFaces,
                        owner,
                        pf,
                        intf
                    );
                },
                exec_
            );

        }
    }

    H1_.internalField() /= psi_.mesh().V();
    H1_.correctBoundaryConditions();

    return tH1;
}


template<class Type>
Foam::tmp<Foam::deviceGeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::deviceFvMatrix<Type>::flux() const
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

    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tfieldFlux
    (
        new deviceGeometricField<Type, fvsPatchField, surfaceMesh>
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
            devicelduMatrix::faceH(psi_.internalField().component(cmpt))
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

template<class Type>
void Foam::deviceFvMatrix<Type>::setValues
(
    const deviceField<label>& cellLabels,
    const deviceField<Type>& values
)
{
    const deviceMesh& mesh = psi_.mesh();

    // const PtrList<deviceField<label>>& cells = mesh.cellFaces();
    // const deviceField<label>& own = mesh.owner();
    // const deviceField<label>& nei = mesh.neighbour();

    // deviceField<scalar>& Diag = diag();

    //Field<Type>& psi = const_cast<GeometricField<Type, fvPatchField, volMesh>&>(psi_).primitiveFieldRef();
    deviceField<Type>& psi = const_cast<deviceField<scalar>&>(psi_.internalField());

    // Following actions:
    // - adjust local field psi
    // - set local matrix to be diagonal (so adjust source)
    // - cut connections to neighbours
    // - make (on non-adjusted cells) contribution explicit

    if (symmetric() || asymmetric())
    {
        std::visit([&mesh, &cellLabels, &values, this](const auto& exec)
                   {exec.template setMatrix<Type>(mesh, cellLabels, values, this->upper(), this->lower(), 
                                                  this->source_, this->internalCoeffs_, this->boundaryCoeffs_);},
                   exec_);
        
        /*forAll(cellLabels, i)
        {
            const label celli = cellLabels[i];
            const Type& value = values[i];

            for(label i=0; i<cells[celli].size(); ++i) //(const label facei : cells[celli])
            {
                const label facei = cells[celli][i];
                if (facei < mesh.nInternalFaces()) // mesh.isInternalFace(facei))
                {
                    if (symmetric())
                    {
                        if (celli == own[facei])
                        {
                            source_[nei[facei]] -= upper()[facei]*value;
                        }
                        else
                        {
                            source_[own[facei]] -= upper()[facei]*value;
                        }

                        upper()[facei] = 0.0;
                    }
                    else
                    {
                        if (celli == own[facei])
                        {
                            source_[nei[facei]] -= lower()[facei]*value;
                        }
                        else
                        {
                            source_[own[facei]] -= upper()[facei]*value;
                        }

                        upper()[facei] = 0.0;
                        lower()[facei] = 0.0;
                    }
                }
                else
                {
                    const label patchi = mesh.openFoamMesh().boundaryMesh().whichPatch(facei);

                    if (internalCoeffs_[patchi].size())
                    {
                        const label patchFacei =
                            mesh.openFoamMesh().boundaryMesh()[patchi].whichFace(facei);

                        internalCoeffs_[patchi][patchFacei] = Zero;
                        boundaryCoeffs_[patchi][patchFacei] = Zero;
                    }
                }
            }
        }*/
    }

    // Note: above loop might have affected source terms on adjusted cells
    // so make sure to adjust them afterwards
    std::visit([&cellLabels, &values, &psi, this](const auto& exec)
               {exec.template setVectors(cellLabels, values, this->diag(), psi, this->source_);},
               exec_);
    /*forAll(cellLabels, i)
    {
        const label celli = cellLabels[i];
        const Type& value = values[i];

        psi[celli] = value;
        source_[celli] = value*Diag[celli];
    }*/
}

template<class Type>
void Foam::deviceFvMatrix<Type>::setReference
(
    const label celli,
    const Type& value,
    const bool forceReference
)
{
    if ((forceReference || true /*psi_.needReference()*/) && celli >= 0)
    {
        deviceField<Type>& source = this->source();
        deviceField<scalar>& diag = this->diag();

        std::visit
        (
            [
                celli,
                value,
                &source,
                &diag
            ]
            (const auto& exec)
            {
                exec.template setReference<Type>
                (
                    celli,
                    value,
                    source,
                    diag
                );
            },
            exec_
        );

    }
}

template<class Type>
void Foam::deviceFvMatrix<Type>::addBoundaryDiag
(
    deviceField<scalar>& diag,
    const direction cmpt
) const
{
    label numPatches = psi_.mesh().boundaryMesh().size();
    for(label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label beginFace = psi_.mesh().boundaryMesh()[patchi].begin();
        const label size = psi_.mesh().boundaryMesh()[patchi].size();
        const deviceField<label>& owner = psi_.mesh().owner();
        tmp<deviceField<scalar>> internalCoeffsRef = this->internalCoeffs_[patchi].component(cmpt);
        const deviceField<scalar>& internalCoeffs = internalCoeffsRef.ref();

        std::visit
        (
            [
                beginFace,
                size,
                &owner,
                &internalCoeffs,
                &diag
            ]
            (const auto& exec)
            {
                exec.addBoundaryDiagToInternalField
                (
                    beginFace,
                    size,
                    owner,
                    internalCoeffs,
                    diag
                );
            },
            exec_
        );

    }

    return;
}

template<class Type>
void Foam::deviceFvMatrix<Type>::addCmptAvBoundaryDiag
(
    deviceField<scalar>& diag
) const
{
    label numPatches = psi_.mesh().boundaryMesh().size();
    for(label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label beginFace = psi_.mesh().boundaryMesh()[patchi].begin();
        const label size = psi_.mesh().boundaryMesh()[patchi].size();
        const deviceField<label>& owner = psi_.mesh().owner();
        const deviceField<Type>& internalCoeffs = this->internalCoeffs_[patchi];

        std::visit
        (
            [
                beginFace,
                size,
                &owner,
                &internalCoeffs,
                &diag
            ]
            (const auto& exec)
            {
                exec.template addCmptAvBoundaryDiagToInternalField<Type>
                (
                    beginFace,
                    size,
                    owner,
                    internalCoeffs,
                    diag
                );
            },
            exec_
        );

    }

    return;
}

template<class Type>
void Foam::deviceFvMatrix<Type>::addBoundarySource
(
    deviceField<Type>& source,
    const bool couples
) const
{
    label numPatches = psi_.mesh().boundaryMesh().size();
    for(label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label beginFace = psi_.mesh().boundaryMesh()[patchi].begin();
        const label size = psi_.mesh().boundaryMesh()[patchi].size();
        const deviceField<label>& owner = psi_.mesh().owner();
        const deviceField<Type>& pbc = this->boundaryCoeffs_[patchi];

        if (!psi_.boundaryField()[patchi].coupled())
        {

            std::visit
            (
                [
                    beginFace,
                    size,
                    &owner,
                    &pbc,
                    &source
                ]
                (const auto& exec)
                {
                    exec.template addToSource<Type>
                    (
                        beginFace,
                        size,
                        owner,
                        pbc,
                        source
                    );
                },
                exec_
            );

        }
        else if (couples)
        {
            const devicePatchField<Type>& ptf = psi_.boundaryField()[patchi];
            const tmp<deviceField<Type>> tpnf = ptf.patchNeighbourField();
            const deviceField<Type>& pnf = tpnf();

            std::visit
            (
                [
                    beginFace,
                    size,
                    &owner,
                    &pbc,
                    &pnf,
                    &source
                ]
                (const auto& exec)
                {
                    exec.template coupledAddToSource<Type>
                    (
                        beginFace,
                        size,
                        owner,
                        pbc,
                        pnf,
                        source
                    );
                },
                exec_
            );

        }
    }

    return;
}

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

template<class Type>
void Foam::deviceFvMatrix<Type>::negate()
{
    devicelduMatrix::negate();
    source_.negate();
    internalCoeffs_.negate();
    boundaryCoeffs_.negate();

    if (faceFluxCorrectionPtr_)
    {
        faceFluxCorrectionPtr_->negate();
    }
}

template<class Type>
void Foam::deviceFvMatrix<Type>::operator+=(const deviceFvMatrix<Type>& fvmv)
{
    internalCoeffs_ += fvmv.internalCoeffs_;
    boundaryCoeffs_ += fvmv.boundaryCoeffs_;
    source_ += fvmv.source_;
    devicelduMatrix::operator+=(fvmv);
}

template<class Type>
void Foam::deviceFvMatrix<Type>::operator+=(const tmp<deviceFvMatrix<Type>>& tfvmv)
{
    operator+=(tfvmv());
    tfvmv.clear();
}

template<class Type>
void Foam::deviceFvMatrix<Type>::operator+=(const deviceGeometricField<Type, fvPatchField, volMesh>& vf)
{
    source_ -= vf.internalField() * vf.mesh().V();
}

template<class Type>
void Foam::deviceFvMatrix<Type>::operator+=(const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvf)
{
    operator+=(tvf());
    tvf.clear();
}

template<class Type>
void Foam::deviceFvMatrix<Type>::operator-=(const deviceFvMatrix<Type>& fvmv)
{
    internalCoeffs_ -= fvmv.internalCoeffs_;
    boundaryCoeffs_ -= fvmv.boundaryCoeffs_;
    source_ -= fvmv.source_;
    devicelduMatrix::operator-=(fvmv);
}

template<class Type>
void Foam::deviceFvMatrix<Type>::operator-=(const tmp<deviceFvMatrix<Type>>& tfvmv)
{
    operator-=(tfvmv());
    tfvmv.clear();
}

// * * * * * * * * * * * * * * * Global Operators  * * * * * * * * * * * * * //

//- Solve returning the solution statistics given convergence tolerance,
//- deleting temporary matrix after solution.
//  Uses solver controls from fvSolution
template<class Type>
Foam::SolverPerformance<Type> Foam::solve
(
    const tmp<deviceFvMatrix<Type>>& tmat
)
{
    SolverPerformance<Type> solverPerf(tmat.constCast().solve());

    tmat.clear();

    return solverPerf;
}

template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>> Foam::operator+
(
    const tmp<deviceFvMatrix<Type>>& tA,
    const tmp<deviceFvMatrix<Type>>& tB
)
{
    // checkMethod(tA(), tB(), "+");
    tmp<deviceFvMatrix<Type>> tC(tA.ptr());
    tC.ref() += tB();
    tB.clear();
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>> Foam::operator+
(
    const tmp<deviceFvMatrix<Type>>& tA,
    const tmp<deviceField<Type>>& tsu
)
{
    // checkMethod(tA(), tB(), "+");
    tmp<deviceFvMatrix<Type>> tC(tA.ptr());
    tC.ref().source() += tsu()*tC().psi().mesh().V();
    tsu.clear();
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>> Foam::operator+
(
    const tmp<deviceFvMatrix<Type>>& tA,
    const Type& su
)
{
    //checkMethod(tA(), su, "+");
    tmp<deviceFvMatrix<Type>> tC(tA.ptr());
    tC.ref().source() -= su*tC().psi().mesh().V();
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>> Foam::operator-
(
    const tmp<deviceFvMatrix<Type>>& tA,
    const tmp<deviceFvMatrix<Type>>& tB
)
{
    // checkMethod(tA(), tB(), "+");
    tmp<deviceFvMatrix<Type>> tC(tA.ptr());
    tC.ref() -= tB();
    tB.clear();
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>> Foam::operator-
(
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tsu,
    const tmp<deviceFvMatrix<Type>>& tA
)
{
    // checkMethod(tA(), tB(), "+");
    tmp<deviceFvMatrix<Type>> tC(tA.ptr());
    tC.ref().negate();
    tC.ref().source() -= tsu().internalField()*tsu().mesh().V();
    tsu.clear();
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>> Foam::operator-
(
    const tmp<deviceField<Type>>& tsu,
    const tmp<deviceFvMatrix<Type>>& tA
)
{
    // checkMethod(tA(), tB(), "+");
    tmp<deviceFvMatrix<Type>> tC(tA.ptr());
    tC.ref().negate();
    tC.ref().source() -= tsu()*tC.cref().psi().mesh().V();
    tsu.clear();
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>> Foam::operator==
(
    const tmp<deviceFvMatrix<Type>>& tA,
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tb
)
{
    // checkMethod(tA(), tb(), "+");
    tmp<deviceFvMatrix<Type>> tC(tA.ptr());
    tC.ref().source() += tb().internalField() * tb().mesh().V();
    tb.clear();
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>> Foam::operator==
(
    const deviceFvMatrix<Type>& tA,
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tb
)
{
    // checkMethod(tA(), tb(), "+");
    tmp<deviceFvMatrix<Type>> tC = tmp<deviceFvMatrix<Type>>::New(tA);
    tC.ref().source() += tb().internalField() * tb().mesh().V();
    tb.clear();
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceFvMatrix<Type>> Foam::operator==
(
    const tmp<deviceFvMatrix<Type>>& tA,
    const tmp<deviceFvMatrix<Type>>& tB
)
{
    // checkMethod(tA(), tb(), "+");
    return (tA-tB);
}
