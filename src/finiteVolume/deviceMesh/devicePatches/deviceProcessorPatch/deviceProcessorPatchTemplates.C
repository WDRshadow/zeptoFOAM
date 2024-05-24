/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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

#include "deviceProcessorPatch.H"
#include "synchronize.H"

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //
template<typename T>
void Foam::deviceProcessorPatch::send
(
    const UPstream::commsTypes commsType,
    const deviceList<T>& f
) const
{
    const label nBytes = f.byteSize();

    if
    (
        commsType == UPstream::commsTypes::blocking
     || commsType == UPstream::commsTypes::scheduled
    )
    {
        deviceSynchronize();
        UOPstream::write
        (
            commsType,
            neighbProcNo(),
            f.cdata_bytes(),
            nBytes,
            tag(),
            comm()
        );
    }
    else if (commsType == UPstream::commsTypes::nonBlocking)
    {
        resizeBuf(byteSendBuf_, nBytes);
        std::memcpy
        (
            static_cast<void*>(byteSendBuf_.data()), f.cdata(), nBytes
        );

        resizeBuf(byteRecvBuf_, nBytes);

        if (!nBytes)
        {
            // Can skip empty messages
            return;
        }

        UIPstream::read
        (
            commsType,
            neighbProcNo(),
            byteRecvBuf_.data(),
            nBytes,
            tag(),
            comm()
        );

        deviceSynchronize();
        UOPstream::write
        (
            commsType,
            neighbProcNo(),
            byteSendBuf_.cdata(),
            nBytes,
            tag(),
            comm()
        );
    }
    else
    {
        FatalErrorInFunction
            << "Unsupported communications type " << int(commsType)
            << exit(FatalError);
    }
}

template<typename T>
void Foam::deviceProcessorPatch::compressedSend
(
    const UPstream::commsTypes commsType,
    const deviceList<T>& f
) const
{
    //TODO Think about compressedSend once cuda implementation is defined
    //if
    //(
    //    f.size()
    // && UPstream::floatTransfer
    // && (!std::is_integral<T>::value && sizeof(scalar) != sizeof(float))
    //)
    //{
    //    static const label nCmpts =
    //    (
    //        // Placeholder value for unusable template instantiation
    //        std::is_integral<T>::value
    //      ? 1
    //      : sizeof(T)/sizeof(scalar)
    //    );
    //    const label nm1 = (f.size() - 1)*nCmpts;
    //    const label nBytes = f.size()*nCmpts*sizeof(float);

    //    const scalar *sArray = reinterpret_cast<const scalar*>(f.cdata());
    //    const scalar *slast = &sArray[nm1];
    //    resizeBuf(byteSendBuf_, nBytes);
    //    float *fArray = reinterpret_cast<float*>(byteSendBuf_.data());

    //    for (label i=0; i<nm1; i++)
    //    {
    //        fArray[i] = sArray[i] - slast[i%nCmpts];
    //    }

    //    reinterpret_cast<T&>(fArray[nm1]) = f.last();

    //    if
    //    (
    //        commsType == UPstream::commsTypes::blocking
    //     || commsType == UPstream::commsTypes::scheduled
    //    )
    //    {
    //        deviceSynchronize();
    //        UOPstream::write
    //        (
    //            commsType,
    //            neighbProcNo(),
    //            byteSendBuf_.cdata(),
    //            nBytes,
    //            tag(),
    //            comm()
    //        );
    //    }
    //    else if (commsType == UPstream::commsTypes::nonBlocking)
    //    {
    //        resizeBuf(byteRecvBuf_, nBytes);

    //        UIPstream::read
    //        (
    //            commsType,
    //            neighbProcNo(),
    //            byteRecvBuf_.data(),
    //            nBytes,
    //            tag(),
    //            comm()
    //        );

    //        deviceSynchronize();
    //        UOPstream::write
    //        (
    //            commsType,
    //            neighbProcNo(),
    //            byteSendBuf_.cdata(),
    //            nBytes,
    //            tag(),
    //            comm()
    //        );
    //    }
    //    else
    //    {
    //        FatalErrorInFunction
    //            << "Unsupported communications type " << int(commsType)
    //            << exit(FatalError);
    //    }
    //}
    //else
    //{
        this->send(commsType, f);
    //}
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //
// ************************************************************************* //
