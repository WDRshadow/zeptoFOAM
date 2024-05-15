/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2023      Cineca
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

Description
    devicelduMatrix member H operations.

\*---------------------------------------------------------------------------*/

#include "devicelduMatrix.H"
#include "kernels.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::devicelduMatrix::H(const Foam::deviceField<Type>& psi) const
{
    tmp<deviceField<Type>> tHpsi
    (
        new deviceField<Type>(this->mesh().nCells(), Zero)
    );

    if (this->lowerPtr_ || this->upperPtr_)
    {
        deviceField<Type>& Hpsi = tHpsi.ref();

        std::visit
        (
            [
                this,
                &psi,
                &Hpsi
            ]
            (const auto& exec)
            {
                exec.template computeH<Type>
                (
                    *this,
                    psi,
                    Hpsi
                );
            },
            exec_
        );
        deviceSynchronize();

    }

    return tHpsi;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::devicelduMatrix::H(const tmp<Foam::deviceField<Type>>& tpsi) const
{
    tmp<deviceField<Type>> tHpsi(H(tpsi()));
    tpsi.clear();
    return tHpsi;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::devicelduMatrix::faceH(const Foam::deviceField<Type>& psi) const
{
    tmp<deviceField<Type>> tfaceHpsi
    (
        new deviceField<Type>(this->mesh().nInternalFaces(), Zero)
    );

       if (this->lowerPtr_ || this->upperPtr_)
    {
        deviceField<Type>& faceHpsi = tfaceHpsi.ref();

        std::visit
        (
            [
                this,
                &psi,
                &faceHpsi
            ]
            (const auto& exec)
            {
                exec.template computeFaceH<Type>
                (
                    *this,
                    psi,
                    faceHpsi
                );
            },
            exec_
        );
        deviceSynchronize();

    }
    else
    {
        FatalErrorInFunction
            << "Cannot calculate faceH"
            " the matrix does not have any off-diagonal coefficients."
            << exit(FatalError);
    }

    return tfaceHpsi;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::devicelduMatrix::faceH(const tmp<Foam::deviceField<Type>>& tpsi) const
{
    tmp<deviceField<Type>> tfaceHpsi(faceH(tpsi()));
    tpsi.clear();
    return tfaceHpsi;
}

// ************************************************************************* //
