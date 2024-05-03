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

#include "cpuProcessorPatchFieldExecutor.H"
#include "deviceProcessorPatchField.H"
#include "deviceMesh.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<typename T>
void Foam::cpuProcessorPatchFieldExecutor::copyInternalToBuffer
(
    const deviceProcessorPatchField<T>& patchField,
    const deviceField<scalar>& psiInternal,
    deviceField<scalar>& scalarSendBuf
) const
{
    forAll(scalarSendBuf, facei)
    {
        label own = patchField.mesh().owner()[facei + patchField.begin()];
        scalarSendBuf[facei] = psiInternal[own];
    }
    return;
}

template<typename T>
void Foam::cpuProcessorPatchFieldExecutor::interfaceMatrixResultAdd
(
    const deviceProcessorPatchField<T>& patchField,
    const deviceField<scalar>& coeffs,
    const deviceField<scalar>& scalarRecvBuf,
    deviceField<scalar>& result
) const
{
    forAll(scalarRecvBuf, facei)
    {
        label own = patchField.mesh().owner()[facei + patchField.begin()];
        result[own] += coeffs[facei]*scalarRecvBuf[facei];
    }
    return;
}

template<typename T>
void Foam::cpuProcessorPatchFieldExecutor::interfaceMatrixResultSubtract
(
    const deviceProcessorPatchField<T>& patchField,
    const deviceField<scalar>& coeffs,
    const deviceField<scalar>& scalarRecvBuf,
    deviceField<scalar>& result
) const
{
    forAll(scalarRecvBuf, facei)
    {
        label own = patchField.mesh().owner()[facei + patchField.begin()];
        result[own] -= coeffs[facei]*scalarRecvBuf[facei];
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeCpuProcessorPatchFieldExecutor(T)                                   \
    template                                                                    \
    void Foam::cpuProcessorPatchFieldExecutor::copyInternalToBuffer<T>          \
    (                                                                           \
        const deviceProcessorPatchField<T>& patchField,                         \
        const deviceField<scalar>& psiInternal,                                 \
        deviceField<scalar>& scalarSendBuf                                      \
    ) const;                                                                    \
    template                                                                    \
    void Foam::cpuProcessorPatchFieldExecutor::interfaceMatrixResultAdd<T>      \
    (                                                                           \
        const deviceProcessorPatchField<T>& patchField,                         \
        const deviceField<scalar>& coeffs,                                      \
        const deviceField<scalar>& scalarRecvBuf,                               \
        deviceField<scalar>& result                                             \
    ) const;                                                                    \
    template                                                                    \
    void Foam::cpuProcessorPatchFieldExecutor::interfaceMatrixResultSubtract<T> \
    (                                                                           \
        const deviceProcessorPatchField<T>& patchField,                         \
        const deviceField<scalar>& coeffs,                                      \
        const deviceField<scalar>& scalarRecvBuf,                               \
        deviceField<scalar>& result                                             \
    ) const;

makeCpuProcessorPatchFieldExecutor(Foam::scalar)
makeCpuProcessorPatchFieldExecutor(Foam::vector)
makeCpuProcessorPatchFieldExecutor(Foam::tensor)

// ************************************************************************* //

