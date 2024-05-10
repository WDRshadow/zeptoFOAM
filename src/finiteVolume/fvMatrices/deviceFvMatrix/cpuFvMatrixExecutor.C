/*---------------------------------------------------------------------------*  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     |
    \  /    A nd           | www.openfoam.com
     \/     M anipulation  |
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

#include "cpuFvMatrixExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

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

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecpuFvMatrixExecutor(Type)                                          \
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
    ) const;

makecpuFvMatrixExecutor(scalar)
makecpuFvMatrixExecutor(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

