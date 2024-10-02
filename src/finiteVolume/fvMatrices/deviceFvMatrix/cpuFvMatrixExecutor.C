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

#include "cpuFvMatrixExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<class Type>
void Foam::cpuFvMatrixExecutor::coupledPatchRelax
(
    const label beginFace,
    const deviceField<label>& owner,
    const deviceField<Type>& iCoeffs,
    const deviceField<Type>& pCoeffs,
    deviceField<scalar>& D,
    deviceField<scalar>& sumOff
) const
{
    const label nPatchFaces = iCoeffs.size();
    for(label facei=0; facei<nPatchFaces; ++facei)
    {
        const label own = owner[beginFace + facei];
        D[own] += component(iCoeffs[facei], 0);
        sumOff[own] += mag(component(pCoeffs[facei], 0));
    }
}

template<class Type>
void Foam::cpuFvMatrixExecutor::nonCoupledPatchRelax
(
    const label beginFace,
    const deviceField<label>& owner,
    const deviceField<Type>& iCoeffs,
    deviceField<scalar>& D
) const
{
    const label nPatchFaces = iCoeffs.size();
    for(label facei=0; facei<nPatchFaces; ++facei)
    {
        D[owner[beginFace + facei]] += cmptMax(cmptMag(iCoeffs[facei]));
    }
}

void Foam::cpuFvMatrixExecutor::diagRelax
(
    const deviceField<scalar>& sumOff,
    deviceField<scalar>& D
) const
{
    const label nCells = D.size();
    for(label celli=0; celli<nCells; ++celli)
    {
        D[celli] = max(mag(D[celli]), sumOff[celli]);
    }
}

template<class Type>
void Foam::cpuFvMatrixExecutor::coupledPatchUnrelax
(
    const label beginFace,
    const deviceField<label>& owner,
    const deviceField<Type>& iCoeffs,
    deviceField<scalar>& D
) const
{
    const label nPatchFaces = iCoeffs.size();
    for(label facei=0; facei<nPatchFaces; ++facei)
    {
        D[owner[beginFace + facei]] -= component(iCoeffs[facei], 0);
    }
}

template<class Type>
void Foam::cpuFvMatrixExecutor::nonCoupledPatchUnrelax
(
    const label beginFace,
    const deviceField<label>& owner,
    const deviceField<Type>& iCoeffs,
    deviceField<scalar>& D
) const
{
    const label nPatchFaces = iCoeffs.size();
    for(label facei=0; facei<nPatchFaces; ++facei)
    {
        D[owner[beginFace + facei]] -= cmptMin(iCoeffs[facei]);
    }
}

template<class Type>
void cpuFvMatrixExecutor::setReference
(
    const label celli,
    const Type& value,
    deviceField<Type>& source,
    deviceField<scalar>& diag
) const
{
    source[celli] += diag[celli]*value;
    diag[celli] += diag[celli];
    return;
}

void cpuFvMatrixExecutor::addBoundaryDiagToInternalField
(
    const label beginFace,
    const label size,
    const deviceField<label>& owner,
    const deviceField<scalar>& internalCoeffs,
    deviceField<scalar>& diag
) const
{
    for(label facei = 0; facei < size; ++facei)
    {
        diag[owner[facei + beginFace]] += internalCoeffs[facei];
    }
    return;
}

template<class Type>
void cpuFvMatrixExecutor::addCmptAvBoundaryDiagToInternalField
(
    const label beginFace,
    const label size,
    const deviceField<label>& owner,
    const deviceField<Type>& internalCoeffs,
    deviceField<scalar>& diag
) const
{
    for(label facei = 0; facei < size; ++facei)
    {
        diag[owner[facei + beginFace]] += cmptAv(internalCoeffs[facei]);
    }
    return;
}

template<class Type>
void cpuFvMatrixExecutor::addToSource
(
    const label beginFace,
    const label size,
    const deviceField<label>& owner,
    const deviceField<Type>& pbc,
    deviceField<Type>& source
) const
{
    for(label facei = 0; facei < size; ++facei)
    {
        source[owner[facei + beginFace]] += pbc[facei];
    }
    return;
}

template<class Type>
void cpuFvMatrixExecutor::coupledAddToSource
(
    const label beginFace,
    const label size,
    const deviceField<label>& owner,
    const deviceField<Type>& pbc,
    const deviceField<Type>& pnf,
    deviceField<Type>& source
) const
{
    for(label facei = 0; facei < size; ++facei)
    {
        source[owner[facei + beginFace]] += cmptMultiply(pbc[facei], pnf[facei]);
    }
    return;
}

void cpuFvMatrixExecutor::addToInternalField
(
    const label beginFace,
    const label size,
    const deviceField<label>& owner,
    const deviceField<scalar>& pf,
    deviceField<scalar>& intf
) const
{
    for (label facei = 0; facei < size; ++facei)
    {
        intf[owner[facei + beginFace]] += pf[facei];
    }
    return;
}

template<class Type>
void cpuFvMatrixExecutor::setMatrix
(
    const label nIntFaces,
    const deviceField<label> cellLabels,
    const deviceField<label> cellFaces,
    const deviceField<label> cellFacesStart,
    const deviceField<label> faceColoring,
    const deviceField<label> extFacesToPatch,
    const deviceField<label> globToLocFaceIdx,
    const deviceField<label> owner,
    const deviceField<label> neighbour,
    const deviceField<Type> values,
    deviceField<scalar>& upper,
    deviceField<scalar>& lower,
    deviceField<Type>& source,
    FieldField<deviceField, Type>& internalCoeffs,
    FieldField<deviceField, Type>& boundaryCoeffs
) const
{
    const label * const __restrict__ own = owner.begin();
    const label * const __restrict__ nei = neighbour.begin();

    for(label i = 0; i < cellLabels.size(); ++i)
    {
        const label celli = cellLabels[i];
        const Type& value = values[i];

        for(label j=cellFacesStart[i]; j<cellFacesStart[i+1]; ++j)
        {
            const label facei = cellFaces[j];

            if (facei < nIntFaces)
            {
                if (!lower.cdata()) // symmetric())
                {
                    if (celli == own[facei])
                    {
                        source[nei[facei]] -= upper[facei]*value;
                    }
                    else
                    {
                        source[own[facei]] -= upper[facei]*value;
                    }

                    upper[facei] = 0.0;
                }
                else
                {
                    if (celli == own[facei])
                    {
                        source[nei[facei]] -= lower[facei]*value;
                    }
                    else
                    {
                        source[own[facei]] -= upper[facei]*value;
                    }

                    upper[facei] = 0.0;
                    lower[facei] = 0.0;
                }
            }

        }
    }

    for(label patchi=0; patchi < internalCoeffs.size(); ++patchi)
    {
        Type * const __restrict__ internalCoeffsPatchi = internalCoeffs[patchi].begin();
        Type * const __restrict__ boundaryCoeffsPatchi = boundaryCoeffs[patchi].begin();
        for(label i = 0; i < cellLabels.size(); ++i)
        {
            const label celli = cellLabels[i];

            // for(int j=cellFacesStart[celli]; j<cellFacesStart[celli+1]; ++j)
            for(label j=cellFacesStart[i]; j<cellFacesStart[i+1]; ++j)
            {
                const label facei = cellFaces[j];
                const label extFacei = facei - nIntFaces;

                if (facei >= nIntFaces && extFacesToPatch[extFacei] == patchi)
                {
                    const label patchFacei = globToLocFaceIdx[extFacei];

                    internalCoeffsPatchi[patchFacei] = Zero;
                    boundaryCoeffsPatchi[patchFacei] = Zero;
                }
            }
        }
    }

    return;
}


template<class Type>
void cpuFvMatrixExecutor::setVectors
(
    const deviceField<label>& cellLabels,
    const deviceField<Type>& values,
    const deviceField<scalar>& diag,
    deviceField<Type>& psi,
    deviceField<Type>& source
) const
{
    forAll(cellLabels, i)
    {
        const label celli = cellLabels[i];
        const Type& value = values[i];

        psi[celli] = value;
        source[celli] = value*diag[celli];
    }
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecpuFvMatrixExecutor(Type)                                          \
    template                                                                   \
    void cpuFvMatrixExecutor::coupledPatchRelax<Foam::Type>                    \
    (                                                                          \
        const label beginFace,                                                 \
        const deviceField<label>& owner,                                       \
        const deviceField<Type>& iCoeffs,                                      \
        const deviceField<Type>& pCoeffs,                                      \
        deviceField<scalar>& D,                                                \
        deviceField<scalar>& sumOff                                            \
    ) const;                                                                   \
    template                                                                   \
    void cpuFvMatrixExecutor::nonCoupledPatchRelax<Foam::Type>                 \
    (                                                                          \
        const label beginFace,                                                 \
        const deviceField<label>& owner,                                       \
        const deviceField<Type>& iCoeffs,                                      \
        deviceField<scalar>& D                                                 \
    ) const;                                                                   \
    template                                                                   \
    void Foam::cpuFvMatrixExecutor::coupledPatchUnrelax<Foam::Type>            \
    (                                                                          \
        const label beginFace,                                                 \
        const deviceField<label>& owner,                                       \
        const deviceField<Type>& iCoeffs,                                      \
        deviceField<scalar>& D                                                 \
    ) const;                                                                   \
    template                                                                   \
    void Foam::cpuFvMatrixExecutor::nonCoupledPatchUnrelax<Foam::Type>         \
    (                                                                          \
        const label beginFace,                                                 \
        const deviceField<label>& owner,                                       \
        const deviceField<Type>& iCoeffs,                                      \
        deviceField<scalar>& D                                                 \
    ) const;                                                                   \
    template                                                                   \
    void cpuFvMatrixExecutor::setReference<Foam::Type>                         \
    (                                                                          \
        const label celli,                                                     \
        const Type& value,                                                     \
        deviceField<Type>& source,                                             \
        deviceField<scalar>& diag                                              \
    ) const;                                                                   \
    template                                                                   \
    void cpuFvMatrixExecutor::addCmptAvBoundaryDiagToInternalField<Foam::Type> \
    (                                                                          \
        const label beginFace,                                                 \
        const label size,                                                      \
        const deviceField<label>& owner,                                       \
        const deviceField<Type>& internalCoeffs,                               \
        deviceField<scalar>& diag                                              \
    ) const;                                                                   \
    template                                                                   \
    void cpuFvMatrixExecutor::addToSource<Foam::Type>                          \
    (                                                                          \
        const label beginFace,                                                 \
        const label size,                                                      \
        const deviceField<label>& owner,                                       \
        const deviceField<Type>& pbc,                                          \
        deviceField<Type>& source                                              \
    ) const;                                                                   \
    template                                                                   \
    void cpuFvMatrixExecutor::coupledAddToSource<Foam::Type>                   \
    (                                                                          \
        const label beginFace,                                                 \
        const label size,                                                      \
        const deviceField<label>& owner,                                       \
        const deviceField<Type>& pbc,                                          \
        const deviceField<Type>& pnf,                                          \
        deviceField<Type>& source                                              \
    ) const;                                                                   \
    template                                                                   \
    void cpuFvMatrixExecutor::setMatrix<Foam::Type>                            \
    (                                                                          \
        const label nIntFaces,                                                 \
        const deviceField<label> cellLabels,                                   \
        const deviceField<label> cellFaces,                                    \
        const deviceField<label> cellFacesStart,                               \
        const deviceField<label> faceColoring,                                 \
        const deviceField<label> extFacesToPatch,                              \
        const deviceField<label> globToLocFaceIdx,                             \
        const deviceField<label> owner,                                        \
        const deviceField<label> neighbour,                                    \
        const deviceField<Type> values,                                        \
        deviceField<scalar>& upper,                                            \
        deviceField<scalar>& lower,                                            \
        deviceField<Type>& source,                                             \
        FieldField<deviceField, Type>& internalCoeffs,                         \
        FieldField<deviceField, Type>& boundaryCoeffs                          \
    ) const;                                                                   \
    template                                                                   \
    void cpuFvMatrixExecutor::setVectors<Foam::Type>                           \
    (                                                                          \
        const deviceField<label>& cellLabels,                                  \
        const deviceField<Type>& values,                                       \
        const deviceField<scalar>& diag,                                       \
        deviceField<Type>& psi,                                                \
        deviceField<Type>& source                                              \
    ) const;

makecpuFvMatrixExecutor(scalar)
makecpuFvMatrixExecutor(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

