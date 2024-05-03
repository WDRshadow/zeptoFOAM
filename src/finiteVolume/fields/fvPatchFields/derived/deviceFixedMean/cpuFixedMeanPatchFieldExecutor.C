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

#include "cpuFixedMeanPatchFieldExecutor.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template <typename T>
void Foam::cpuFixedMeanPatchFieldExecutor::fixedMeanCalculation
(
    const int sizeNV,
    const deviceField<scalar>& magSf,
    const deviceField<T>& newValues,
    deviceField<scalar>& meanValuePsiNum,
    deviceField<scalar>& meanValuePsiDen
) const
{
    const label nComps = pTraits<T>::nComponents;
    const scalar* newValuesPtr = reinterpret_cast<const scalar*>(newValues.cdata());
    for (label i=0; i<sizeNV; i++)
    {
        meanValuePsiDen[0] += magSf[i];
        for (label j=0; j<nComps; j++)
        {
          meanValuePsiNum[j] += magSf[i]*newValuesPtr[i*nComps+j];
        }
    }
    return;
}

template <typename T>
void Foam::cpuFixedMeanPatchFieldExecutor::NVUpdate
(
    const int sizeNV,
    const deviceField<scalar>& meanValueDevice,
    const deviceField<scalar>& meanValuePsi,
    deviceField<T>& newValues
) const
{
    const label nComps = pTraits<T>::nComponents;
    if (sizeNV > 0)
    {
        const double* mvPtr = reinterpret_cast<const double*>(meanValueDevice.cdata());
        double* newValuesPtr = reinterpret_cast<double*>(newValues.data());
        for (label i=0; i<sizeNV; i++)
        {
            for (label j=0; j<nComps;j++)
            {
                newValuesPtr[i*nComps+j] += (mvPtr[j] - meanValuePsi[j]);
            }
        }
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeCpuFixedMeanPatchFieldExecutor(T)                                   \
    template void Foam::cpuFixedMeanPatchFieldExecutor::fixedMeanCalculation<T> \
    (                                                                           \
        const int sizeNV,                                                       \
        const deviceField<scalar>& magSf,                                       \
        const deviceField<T>& newValues,                                        \
        deviceField<scalar>& meanValuePsiNum,                                   \
        deviceField<scalar>& meanValuePsiDen                                    \
    ) const;                                                                    \
    template void Foam::cpuFixedMeanPatchFieldExecutor::NVUpdate<T>             \
    (                                                                           \
        const int sizeNV,                                                       \
        const deviceField<scalar>& meanValueDevice,                             \
        const deviceField<scalar>& meanValuePsi,                                \
        deviceField<T>& newValues                                               \
    ) const;

makeCpuFixedMeanPatchFieldExecutor(Foam::scalar)
makeCpuFixedMeanPatchFieldExecutor(Foam::vector)
makeCpuFixedMeanPatchFieldExecutor(Foam::tensor)

// ************************************************************************* //
