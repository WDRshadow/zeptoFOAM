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

#include "cpuWALEExecutor.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cpuWALEExecutor::SdWALE
(
    const deviceField<tensor>& gradU,
    deviceField<tensor>& sdVf
) const
{
    for (label ti = 0; ti < sdVf.size(); ++ti)
    {
        sdVf[ti] = devSymm(gradU[ti] & gradU[ti]);
    }
    return;
}

void Foam::cpuWALEExecutor::magSqrGUWALE
(
    const deviceField<tensor>& gradU,
    const deviceField<tensor>& sdVf,
    deviceField<scalar>& magSqrSdVf,
    deviceField<scalar>& magSqrSymmGU
) const
{
    const scalar* gU = reinterpret_cast<const scalar*>(gradU.cdata());
    const scalar* sd = reinterpret_cast<const scalar*>(sdVf.cdata());

    for (label ti = 0; ti < magSqrSdVf.size(); ++ti)
    {
        magSqrSdVf[ti] = magSqr(sd[9*ti+0]) + 2*magSqr(sd[9*ti+1]) + 2*magSqr(sd[9*ti+2])
                                            +   magSqr(sd[9*ti+4]) + 2*magSqr(sd[9*ti+5])
                                            +   magSqr(sd[9*ti+8]);

        magSqrSymmGU[ti] =   magSqr(gU[9*ti+0])
                         + 2*magSqr(0.5*(gU[9*ti+1] + gU[9*ti+3]))
                         + 2*magSqr(0.5*(gU[9*ti+2] + gU[9*ti+6]))
                         +   magSqr(gU[9*ti+4])
                         + 2*magSqr(0.5*(gU[9*ti+5] + gU[9*ti+7]))
                         +   magSqr(gU[9*ti+8]);
    }
    return;
}

void Foam::cpuWALEExecutor::kRetWALE
(
    const scalar Ck,
    const scalar Cw,
    const deviceField<scalar>& delta,
    const deviceField<scalar>& magSqrSd,
    const deviceField<scalar>& magSqrSymmGU,
    deviceField<scalar>& kRet
) const
{
    const label size = kRet.size();
    for (label ti = 0; ti < size; ++ti)
    {
        kRet[ti] = sqr(sqr(Cw)*delta[ti]/Ck)*
        (
            pow3(magSqrSd[ti])
            /(
                sqr
                (
                      pow(magSqrSymmGU[ti],5.0/2.0)
                    + pow(magSqrSd[ti],5.0/4.0)
                )
                + SMALL
            )
        );
    }
    return;
}

void Foam::cpuWALEExecutor::divArgWALE
(
    const deviceField<scalar>& nuEff,
    const deviceField<tensor>& gradU,
    deviceField<tensor>& divArg
) const
{
    const label size = gradU.size();
    for (label i = 0; i < size; ++i)
    {
        divArg[i] = nuEff[i]*dev2(T(gradU[i]));
    }
    return;
}

void Foam::cpuWALEExecutor::correctNut
(
    const scalar Ck,
    const deviceField<scalar>& delta,
    const deviceField<scalar>& k,
    deviceField<scalar>& nut
) const
{
    const double* deltaIntPtr = delta.cdata();
    const double* kIntPtr = k.cdata();
    double* nutIntPtr = nut.data();
    for (label i = 0; i < nut.size(); i++)
    {
        nutIntPtr[i] = Ck*deltaIntPtr[i]*sqrt(kIntPtr[i]);
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //
