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

/* * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * */

template<class Type>
tmp<deviceField<typename typeOfMag<Type>::type>> mag
(const deviceField<Type>& fld)
{
    typedef typename typeOfMag<Type>::type resultType;

    tmp<deviceField<resultType>> tres = tmp<deviceField<resultType>>::New(fld.size());
    deviceField<resultType>& res = tres.ref();
    std::visit([&fld, &res](const auto& exec)
               { exec.template magExecutor<Type>(fld, res); },
                 fld.exec());
    return tres;
}

// Return element-wise product field
template<class Type>
tmp<deviceField<Type>>
cmptMultiply
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2
)
{
    tmp<deviceField<Type>> tres = tmp<deviceField<Type>>::New(fld1.size());
    deviceField<Type>& res = tres.ref();
    std::visit([&fld1, &fld2, &res](const auto& exec)
               { exec.template cmptMultiplyExecutor<Type>(fld1, fld2, res); },
                 fld1.exec());
    return tres;
}

template<class Type>
scalar sumMag(const deviceField<Type>& fld)
{
    scalar result;
    std::visit([&fld, &result](const auto& exec)
               { exec.template sumMag<Type>(fld, result); },
                 fld.exec());
    return result;
}

template<class Type>
scalar gSumMag
(
    const deviceField<Type>& fld,
    const label comm
)
{
    scalar result = sumMag(fld);
    reduce(result, sumOp<scalar>(), UPstream::msgType(), comm);
    return result;
}

template<class Type>
Type average(const deviceField<Type>& fld)
{
    Type result;
    std::visit([&fld, &result](const auto& exec)
               { exec.template average<Type>(fld, result); },
                 fld.exec());
    return result;
}

template<class Type>
Type gAverage
(
    const deviceField<Type>& fld,
    const label comm
)
{
    Type result = average(fld);
    if(UPstream::parRun())
    {
        List<Type> gatheredRes(UPstream::nProcs());
        gatheredRes[UPstream::myProcNo()] = result;
        Pstream::allGatherList(gatheredRes,  UPstream::msgType(), comm);
        result = average(gatheredRes);
    }
    return result;
}

template<class Type>
Type sum(const deviceField<Type>& fld)
{
    Type result;
    std::visit([&fld, &result](const auto& exec)
               { exec.template sum<Type>(fld, result); },
                 fld.exec());
    return result;
}

template<class Type>
scalar sumProd
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2
)
{
    scalar result;
    std::visit([&fld1, &fld2, &result](const auto& exec)
               { exec.template sumProd<Type>(fld1, fld2, result); },
                 fld1.exec());
    return result;
}


template<class Type>
scalar gSumProd
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2,
    const label comm
)
{
    scalar result = sumProd(fld1, fld2);
    reduce(result, sumOp<scalar>(), UPstream::msgType(), comm);
    return result;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::lerp
(
    const deviceField<Type>& tA,
    const deviceField<Type>& tB,
    const deviceField<scalar>& tC
)
{
    tmp<deviceField<Type>> tD
    (
       new deviceField<Type>(tA.size(), Zero)
    );
    deviceField<Type>& tDRef = tD.ref();
    std::visit([&tA, &tB, &tC, &tDRef](const auto& exec)
               { exec.template lerp<Type>(tA, tB, tC, tDRef); },
                 tA.exec());
    return tD;
};

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::neg
(
    const deviceField<Type>& tA
)
{
    tmp<deviceField<Type>> tB = tA.clone();
    deviceField<Type>& tBRef = tB.ref();
    std::visit([&tA, &tBRef](const auto& exec)
               { exec.neg(tA, tBRef); },
                 tA.exec());
    return tB;
};

template<class Type>
Type Foam::min
(
    const deviceField<Type>& tA
)
{
    Type minValue;

    std::visit([&tA, &minValue](const auto& exec)
               { exec.min(tA, minValue); },
                 tA.exec());

    return minValue;
}

template<class Type>
Type gMin
(
    const deviceField<Type>& fld,
    const label comm
)
{
    Type minValue = min(fld);
    if(UPstream::parRun())
    {
        reduce(minValue, minOp<scalar>(), UPstream::msgType(), UPstream::worldComm);
    }
    return minValue;
}

template<class Type>
Type Foam::max
(
    const deviceField<Type>& tA
)
{
    Type maxValue;

    std::visit([&tA, &maxValue](const auto& exec)
               { exec.max(tA, maxValue); },
                 tA.exec());

    return maxValue;
}

template<class Type>
Type gMax
(
    const deviceField<Type>& fld,
    const label comm
)
{
    Type maxValue = max(fld);
    if(UPstream::parRun())
    {
        reduce(maxValue, maxOp<scalar>(), UPstream::msgType(), UPstream::worldComm);
    }
    return maxValue;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::min
(
    const deviceField<Type>& tA,
    const scalar val
)
{
    tmp<deviceField<Type>> tB = tA.clone();
    deviceField<Type>& tBRef = tB.ref();
    std::visit([&tA, val, &tBRef](const auto& exec)
               { exec.min(tA, val, tBRef); },
                 tA.exec());
    return tB;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::max
(
    const deviceField<Type>& tA,
    const scalar val
)
{
    tmp<deviceField<Type>> tB = tA.clone();
    deviceField<Type>& tBRef = tB.ref();
    std::visit([&tA, val, &tBRef](const auto& exec)
               { exec.max(tA, val, tBRef); },
                 tA.exec());
    return tB;
}

tmp<deviceField<scalar>> fpos0
(
    const deviceField<scalar>& tA
)
{
    tmp<deviceField<scalar>> tB = tA.clone();
    deviceField<scalar>& tBRef = tB.ref();
    std::visit([&tA, &tBRef](const auto& exec)
               { exec.pos0(tA, tBRef); },
                 tA.exec());
    return tB;
};

tmp<deviceField<scalar>> fpos
(
    const deviceField<scalar>& tA
)
{
    tmp<deviceField<scalar>> tB = tA.clone();
    deviceField<scalar>& tBRef = tB.ref();
    std::visit([&tA, &tBRef](const auto& exec)
               { exec.pos(tA, tBRef); },
                 tA.exec());
    return tB;
};

tmp<deviceField<scalar>> sqrt
(
    const deviceField<scalar>& tA
)
{
    tmp<deviceField<scalar>> tB = tA.clone();
    deviceField<scalar>& tBRef = tB.ref();
    std::visit([&tA, &tBRef](const auto& exec)
               { exec.sqrt(tA, tBRef); },
                 tA.exec());
    return tB;
};

tmp<deviceField<scalar>> max
(
    const deviceField<scalar>& tA,
    const deviceField<scalar>& tB
)
{
    tmp<deviceField<scalar>> tC = tA.clone();
    deviceField<scalar>& tCRef = tC.ref();
    std::visit([&tA, &tB, &tCRef](const auto& exec)
               { exec.max(tA, tB, tCRef); },
                 tA.exec());
    return tC;
};

tmp<deviceField<scalar>> min
(
    const deviceField<scalar>& tA,
    const tmp<deviceField<scalar>>& tB
)
{
    tmp<deviceField<scalar>> tC = tA.clone();
    deviceField<scalar>& tCRef = tC.ref();
    std::visit([&tA, &tB, &tCRef](const auto& exec)
               { exec.min(tA, tB.cref(), tCRef); },
                 tA.exec());
    return tC;
};

template<class Type>
tmp<deviceField<typename outerProduct1<Type>::type>> sqr
(
    const deviceField<Type>& fld
)
{
    typedef typename outerProduct1<Type>::type resultType;
    tmp<deviceField<resultType>> tres = tmp<deviceField<resultType>>::New(fld.size(), Zero);
    deviceField<resultType>& res = tres.ref();
    std::visit([&fld, &res](const auto& exec)
               { exec.template sqrExecutor<Type>(fld, res); },
                 fld.exec());
    return tres;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makedeviceFieldFunctions(Type)                                       \
    template                                                                 \
    Foam::tmp<Foam::deviceField<typename Foam::typeOfMag<Foam::Type>::type>> \
    Foam::mag(const deviceField<Type>& fld);                                 \
    template                                                                 \
    Foam::tmp<Foam::deviceField<Foam::Type>>                                 \
    Foam::cmptMultiply                                                       \
    (                                                                        \
        const deviceField<Type>& fld1,                                       \
        const deviceField<Type>& fld2                                        \
    );                                                                       \
    template Foam::scalar Foam::sumMag(const Foam::deviceField<Type>& fld);  \
    template Foam::scalar Foam::gSumMag                                      \
    (                                                                        \
        const Foam::deviceField<Type>& fld,                                  \
        const label comm                                                     \
    );                                                                       \
    template Foam::Type Foam::average(const Foam::deviceField<Type>& fld);   \
    template Foam::Type Foam::gAverage                                       \
    (                                                                        \
        const Foam::deviceField<Type>& fld,                                  \
        const Foam::label comm                                               \
    );                                                                       \
    template Foam::Type Foam::sum(const Foam::deviceField<Type>& fld);       \
    template Foam::scalar Foam::sumProd                                      \
    (                                                                        \
        const Foam::deviceField<Foam::Type>& fld1,                           \
        const Foam::deviceField<Foam::Type>& fld2                            \
    );                                                                       \
    template Foam::scalar Foam::gSumProd                                     \
    (                                                                        \
        const Foam::deviceField<Foam::Type>& fld1,                           \
        const Foam::deviceField<Foam::Type>& fld2,                           \
        const label comm                                                     \
    );                                                                       \
    template Foam::tmp<Foam::deviceField<Foam::Type>> Foam::lerp             \
    (                                                                        \
        const Foam::deviceField<Foam::Type>& tA,                             \
        const Foam::deviceField<Foam::Type>& tB,                             \
        const Foam::deviceField<Foam::scalar>& tC                            \
    );

template Foam::tmp<Foam::deviceField<Foam::scalar>> Foam::neg
(
        const Foam::deviceField<Foam::scalar>& tA
);
template Foam::scalar Foam::min
(
    const deviceField<Foam::scalar>& tA
);
template Foam::scalar Foam::gMin
(
    const deviceField<Foam::scalar>& tA,
    const label comm
);
template Foam::scalar Foam::max
(
    const deviceField<Foam::scalar>& tA
);
template Foam::scalar Foam::gMax
(
    const deviceField<Foam::scalar>& tA,
    const label comm
);
template Foam::tmp<Foam::deviceField<Foam::scalar>> Foam::min
(
    const deviceField<Foam::scalar>& tA,
    const scalar val
);
template Foam::tmp<Foam::deviceField<Foam::scalar>> Foam::max
(
    const deviceField<Foam::scalar>& tA,
    const scalar val
);

template Foam::tmp<Foam::deviceField<typename Foam::outerProduct1<Foam::scalar>::type>> Foam::sqr
(
    const deviceField<Foam::scalar>& fld
);
template Foam::tmp<Foam::deviceField<typename Foam::outerProduct1<Foam::vector>::type>> Foam::sqr
(
    const deviceField<Foam::vector>& fld
);

makedeviceFieldFunctions(scalar)
makedeviceFieldFunctions(vector)
makedeviceFieldFunctions(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// ************************************************************************* //
