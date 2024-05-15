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

#include "devicelduMatrix.H"
#include "deviceField.H"
#include "kernels.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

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
        const label nInternalFaces = this->mesh().nInternalFaces();

        /* const deviceField<Type>& psi = psi; */
        const deviceField<label>& u = this->mesh().neighbour();
        const deviceField<label>& l = this->mesh().owner();
        const deviceField<scalar>& lower = this->lower();
        const deviceField<scalar>& upper = this->upper();
        deviceField<Type>& Hpsi = tHpsi.ref();
        for (label facei = 0; facei < nInternalFaces; facei++)
        {
            Hpsi[u[facei]] -= lower[facei]*psi[l[facei]];
            Hpsi[l[facei]] -= upper[facei]*psi[u[facei]];
        }
    }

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
        const label nInternalFaces = this->mesh().nInternalFaces();

        /* const deviceField<Type>& psi = psi; */
        const deviceField<label>& u = this->mesh().neighbour();
        const deviceField<label>& l = this->mesh().owner();
        const deviceField<scalar>& lower = this->lower();
        const deviceField<scalar>& upper = this->upper();
        deviceField<Type>& faceHpsi = tfaceHpsi.ref();

        for (label facei = 0; facei < nInternalFaces; ++facei)
        {
            faceHpsi[facei] =
                upper[facei]*psi[u[facei]]
              - lower[facei]*psi[l[facei]];
        }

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


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makedevicelduMatrixTemplates(Type)            \
    template Foam::tmp<Foam::deviceField<Foam::Type>> \
    Foam::devicelduMatrix::H<Foam::Type>              \
    (                                                 \
        const deviceField<Type>& psi                  \
    ) const;                                          \
    template Foam::tmp<Foam::deviceField<Foam::Type>> \
    Foam::devicelduMatrix::faceH<Foam::Type>          \
    (                                                 \
        const deviceField<Type>& psi                  \
    ) const;                                          \
    template Foam::tmp<Foam::deviceField<Foam::Type>> \
    Foam::devicelduMatrix::faceH<Foam::Type>          \
    (                                                 \
        const tmp<deviceField<Type>>& tpsi            \
    ) const;

makedevicelduMatrixTemplates(scalar)
makedevicelduMatrixTemplates(vector)

// ************************************************************************* //
