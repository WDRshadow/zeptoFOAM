/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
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

namespace Foam
{

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

// Return mag of each element in the field
template<class Type>
tmp<deviceField<typename typeOfMag<Type>::type>>
mag(const deviceField<Type>& fld);

// Return element-wise product field
template<class Type>
tmp<deviceField<Type>>
cmptMultiply
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2
);

// Return the L1 norm of the field
template<class Type>
scalar sumMag(const deviceField<Type>& fld);

// Return the L1 norm of the field over all processes
template<class Type>
scalar gSumMag
(
    const deviceField<Type>& fld,
    const label comm
);

// Return the average of the field elements
template<class Type>
Type average(const deviceField<Type>& fld);

template<class Type>
Type gAverage
(
    const deviceField<Type>& fld,
    const label comm = UPstream::worldComm
);

// Return the sum of the field elements
template<class Type>
Type sum(const deviceField<Type>& fld);

//- Perform dot product between two fields
template<class Type>
scalar sumProd
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2
);

//- Perform dot product between two fields over all processes
template<class Type>
scalar gSumProd
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2,
    const label comm
);

template<class Type>
tmp<deviceField<Type>> neg
(
    const deviceField<Type>&
);

template<class Type>
Type min
(
    const deviceField<Type>&
);

template<class Type>
Type gMin
(
    const deviceField<Type>& fld,
    const label comm = UPstream::worldComm
);

template<class Type>
Type max
(
    const deviceField<Type>&
);

template<class Type>
Type gMax
(
    const deviceField<Type>& fld,
    const label comm = UPstream::worldComm
);

template<class Type>
tmp<deviceField<Type>> min
(
    const deviceField<Type>&,
    const scalar
);

template<class Type>
tmp<deviceField<Type>> max
(
    const deviceField<Type>&,
    const scalar
);

template<class Type>
tmp<deviceField<Type>> lerp
(
    const deviceField<Type>&,
    const deviceField<Type>&,
    const deviceField<scalar>&
);

tmp<deviceField<scalar>> fpos0
(
    const deviceField<scalar>&
);

tmp<deviceField<scalar>> fpos
(
    const deviceField<scalar>&
);

tmp<deviceField<scalar>> sqrt
(
    const deviceField<scalar>&
);

tmp<deviceField<scalar>> max
(
    const deviceField<scalar>&,
    const deviceField<scalar>&
);

tmp<deviceField<scalar>> min
(
    const deviceField<scalar>&,
    const tmp<deviceField<scalar>>&
);

template<class Type>
tmp<deviceField<typename outerProduct1<Type>::type>> sqr
(
    const deviceField<Type>&
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// ************************************************************************* //
