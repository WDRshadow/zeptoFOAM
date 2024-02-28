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

Class
    class deviceProcessorPatch

Description
    Definition of an object used to handle the data needed to define a
    a single boundary processor patch.

SourceFiles
    deviceProcessorPatch.H
    deviceProcessorPatch.C
*/

#ifndef device_Processor_Patch_H
#define device_Processor_Patch_H

#ifdef have_cuda
#include "cudaList.H"
#else
#include "cpuField.H"
#endif
#include "devicePatch.H"
#include "deviceList.H"
#include "processorFvPatch.H"
#include "fvPatch.H"
#include "UPstream.H"
#include "label.H"
#include "word.H"
// #include "scalar.H"
// #include "vector.H"
#include "error.H"

namespace Foam
{

template<typename Type>
struct devList
{
    #ifdef have_cuda
    typedef cudaList<Type> list;
    #else
    typedef cpuList<Type> list;
    #endif
};

/*---------------------------------------------------------------------------*\
                      Class deviceProcessorPatch Declaration
\*---------------------------------------------------------------------------*/
class deviceProcessorPatch
:
    public devicePatch
{
    //Private members
        // Reference to fvMesh associated patch
        const processorFvPatch& origPatch_;

        //  Only sized and used when compressed or non-blocking comms used.
        mutable devList<char>::list byteSendBuf_;

        //- Receive buffer.
        //  Only sized and used when compressed or non-blocking comms used.
        mutable devList<char>::list byteRecvBuf_;

        //- Increase buffer size if required
        //  Uses the nocopy variant since it will be overwritten
        static void resizeBuf(devList<char>::list& buf, const label len)
        {
            if (buf.size() < len)
            {
                buf.resize_nocopy(len);
            }
        }
protected:

public:
    // Constructor for the class
    deviceProcessorPatch
    (
       const word& name,
       const word& type,
       label       index,
       label       begin,
       label       end,
       const processorFvPatch& orgPatch
    );

    // Default destructor for the class
    ~deviceProcessorPatch() = default;


    // Member functions
        //- Return true only if this is a parallel run
        virtual bool coupled() const
        {
            return UPstream::parRun();
        }

        //- Are the cyclic planes parallel
        const processorFvPatch& origPatch() const
        {
            return origPatch_;
        }

        //- Are the cyclic planes parallel
        bool parallel() const
        {
            return origPatch_.parallel();
        }

        //- Return processor number
        int myProcNo() const noexcept
        {
            return origPatch_.myProcNo();
        }

        //- Return neighbour processor number
        int neighbProcNo() const noexcept
        {
            return origPatch_.neighbProcNo();
        }

        //- Does the processor own the patch ?
        bool owner() const
        {
            return (myProcNo() < neighbProcNo());
        }

        //- Is the processor the patch neighbour ?
        bool neighbour() const
        {
            return !owner();
        }

        //- Return message tag used for sending
        int tag() const
        {
            return UPstream::msgType();
        }

        //- Return communicator used for communication
        label comm() const
        {
            return origPatch_.comm();
        }

        //- Raw send function with data compression
        template<typename T>
        void send
        (
            const UPstream::commsTypes commsType,
            const deviceList<T>& f
        ) const;

        //- Raw send function with data compression
        template<typename T>
        void compressedSend
        (
            const UPstream::commsTypes commsType,
            const deviceList<T>& f
        ) const;

        ////- Raw receive function with data compression
        //template<class Type>
        //void compressedReceive
        //(
        //    const UPstream::commsTypes commsType,
        //    UList<Type>& f
        //) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceProcessorPatchTemplates.C"
#endif

#endif

// ************************************************************************* //
