/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2013-2016 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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

//- Define turbulence model typedefs, with EddyDiffusivity
#define defineDeviceTurbulenceModelTypes(                                            \
    Alpha, Rho, baseModel, BaseModel, Transport)                               \
                                                                               \
    namespace Foam                                                             \
    {                                                                          \
        typedef deviceTurbulenceModel                                          \
        <                                                                      \
            Alpha,                                                             \
            Rho,                                                               \
            baseModel,                                                         \
            Transport                                                          \
        > Transport##baseModel;                                                \
                                                                               \
        typedef BaseModel<Transport>                                           \
            Transport##BaseModel;                                              \
                                                                               \
        typedef devicelaminarModel<Transport##BaseModel>                           \
            devicelaminar##Transport##BaseModel;                                   \
                                                                               \
        typedef deviceRASModel<Transport##BaseModel>                           \
            deviceRAS##Transport##BaseModel;                                   \
                                                                               \
        typedef deviceLESModel<Transport##BaseModel>                           \
            deviceLES##Transport##BaseModel;                                   \
    }
// Legacy name
#define makeDeviceTurbulenceModelTypes(a, b, c, d, e) \
    defineDeviceTurbulenceModelTypes(a, b, c, d, e)


#define makeDeviceBaseTurbulenceModel(Alpha, Rho, baseModel, BaseModel, Transport)   \
    /* Turbulence typedefs */                                                  \
    defineDeviceTurbulenceModelTypes(Alpha, Rho, baseModel, BaseModel, Transport)    \
                                                                               \
    namespace Foam                                                             \
    {                                                                          \
        /* Turbulence selection table */                                       \
        defineTemplateRunTimeSelectionTable                                    \
        (                                                                      \
            Transport##baseModel,                                              \
            dictionary                                                         \
        );                                                                     \
        /* LES models */                                                       \
        defineNamedTemplateTypeNameAndDebug(deviceLES##Transport##BaseModel, 0);     \
                                                                               \
        defineTemplateRunTimeSelectionTable                                    \
        (deviceLES##Transport##BaseModel, dictionary);                               \
                                                                               \
        addToRunTimeSelectionTable                                             \
        (                                                                      \
            Transport##baseModel,                                              \
            deviceLES##Transport##BaseModel,                                         \
            dictionary                                                         \
        );                                                                     \
        /* RAS models */                                                       \
        defineNamedTemplateTypeNameAndDebug(deviceRAS##Transport##BaseModel, 0);     \
                                                                               \
        defineTemplateRunTimeSelectionTable                                    \
        (deviceRAS##Transport##BaseModel, dictionary);                               \
                                                                               \
        addToRunTimeSelectionTable                                             \
        (                                                                      \
            Transport##baseModel,                                              \
            deviceRAS##Transport##BaseModel,                                         \
            dictionary                                                         \
        );                                                                     \
        /* laminar models */                                                       \
        defineNamedTemplateTypeNameAndDebug(devicelaminar##Transport##BaseModel, 0);     \
                                                                               \
        defineTemplateRunTimeSelectionTable                                    \
        (devicelaminar##Transport##BaseModel, dictionary);                               \
                                                                               \
        addToRunTimeSelectionTable                                             \
        (                                                                      \
            Transport##baseModel,                                              \
            devicelaminar##Transport##BaseModel,                                         \
            dictionary                                                         \
        );                                                                     \
    }


#define makeDeviceTemplatedTurbulenceModel(BaseModel, SType, Type)             \
    defineNamedTemplateTypeNameAndDebug                                        \
        (Foam::SType##Models::Type<Foam::BaseModel>, 0);                       \
                                                                               \
    namespace Foam                                                             \
    {                                                                          \
        namespace SType##Models                                                \
        {                                                                      \
            typedef Type<BaseModel> Type##device##SType##BaseModel;            \
                                                                               \
            addToRunTimeSelectionTable                                         \
            (                                                                  \
                device##SType##BaseModel,                                      \
                Type##device##SType##BaseModel,                                \
                dictionary                                                     \
            );                                                                 \
        }                                                                      \
    }


#define makeTurbulenceModel(BaseModel, SType, Type)                            \
    namespace Foam                                                             \
    {                                                                          \
        namespace SType##Models                                                \
        {                                                                      \
            defineTypeNameAndDebug(Type, 0);                                   \
                                                                               \
            addToRunTimeSelectionTable                                         \
            (                                                                  \
                SType##BaseModel,                                              \
                Type,                                                          \
                dictionary                                                     \
            );                                                                 \
        }                                                                      \
    }


// ************************************************************************* //
