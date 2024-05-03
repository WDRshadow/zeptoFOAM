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

#include "deviceFixedMeanPatchField.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"
#include "deviceMesh.H"
#include "deviceTransform.H"

#ifdef have_cuda
template<typename T>Foam::deviceFixedMeanPatchFieldExecutor Foam::deviceFixedMeanPatchField<T>::exec_ = cudaFixedMeanPatchFieldExecutor();
#else
template<typename T>Foam::deviceFixedMeanPatchFieldExecutor Foam::deviceFixedMeanPatchField<T>::exec_ = cpuFixedMeanPatchFieldExecutor();
#endif

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <typename T>
Foam::deviceFixedMeanPatchField<T>::deviceFixedMeanPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const word&           type,
    const T* srcData
):
    Foam::deviceFixedValuePatchField<T>::deviceFixedValuePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    ),
    meanValue_(Foam::Zero)
{
}

// Initialize a field boundary patch. This constructor assumes that the boundary condition does not need internal states.
template <typename T>
Foam::deviceFixedMeanPatchField<T>::deviceFixedMeanPatchField
(
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
):
    Foam::deviceFixedValuePatchField<T>::deviceFixedValuePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    ),
    meanValue_(Foam::Zero)
{
}

// Default destructor for the class
template <typename T>
Foam::deviceFixedMeanPatchField<T>::~deviceFixedMeanPatchField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Return the matrix source coefficients corresponding to the
//  evaluation of the value of this patchField with given weights
template <typename T>
void Foam::deviceFixedMeanPatchField<T>::updateMeanValue
(
    const T value
)
{
    meanValue_ = value;
}

template <typename T>
void Foam::deviceFixedMeanPatchField<T>::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    deviceField<T> newValues(this->patchInternalField());
    int sizeNV = newValues.size();
    //if (sizeNV > 0)
    //{
    //const scalar t = this->db().time().timeOutputValue();
    //Type meanValue = meanValue_->value(t);
    // runtime selection not enabled
    const label nComps = pTraits<T>::nComponents;
    scalarField meanValue(nComps, 0.0);
    for (label j=0; j<nComps;j++)
    {
        meanValue[j] = reinterpret_cast<double*>(&this->meanValue_)[j];
    }

    deviceField<scalar> meanValueDevice(nComps);
    meanValueDevice.copyIn(meanValue.data());

    const deviceField<scalar>& magSf = this->mesh().magSf().boundaryField()[this->patch().index()];

    deviceField<scalar> meanValuePsiNum(nComps, 0.0);
    deviceField<scalar> meanValuePsiDen(1, 0.0);

    std::visit
    (
        [
            sizeNV,
            &magSf,
            &newValues,
            &meanValuePsiNum,
            &meanValuePsiDen
        ]
        (const auto& exec)
        {
            exec.template fixedMeanCalculation<T>
            (
                sizeNV,
                magSf,
                newValues,
                meanValuePsiNum,
                meanValuePsiDen
            );
        },
        exec_
    );

    scalar hostMVD = 0.0;
    scalarField hostMVN(nComps, 0.0);
    meanValuePsiDen.copyOut(&hostMVD);
    meanValuePsiNum.copyOut(hostMVN.data());
    reduce(hostMVD, sumOp<scalar>(), UPstream::msgType(), this->mesh().openFoamMesh().comm());
    for (label j=0; j<nComps;j++)
    {
       reduce(hostMVN[j], sumOp<scalar>(), UPstream::msgType(), this->mesh().openFoamMesh().comm());
    }
    scalarField cpuMVPsi(nComps,0.0);
    for (label j=0; j<nComps;j++)
    {
        cpuMVPsi[j] = hostMVN[j] / hostMVD;
    }

    deviceField<scalar> meanValuePsi(nComps);
    meanValuePsi.copyIn(cpuMVPsi.data());
    scalar magMVPsi = 0.0, magMV = 0.0;
    for (label j=0; j<nComps;j++)
    {
        magMVPsi += cpuMVPsi[j]*cpuMVPsi[j];
        magMV += meanValue[j]*meanValue[j];

    }
    magMVPsi = sqrt(magMVPsi);
    magMV = sqrt(magMV);

    if (magMV > SMALL && magMVPsi > 0.5*magMV)
    {
        newValues *= magMV/magMVPsi;
    }
    else
    {
        std::visit
        (
            [
                sizeNV,
                &meanValueDevice,
                &meanValuePsi,
                &newValues
            ]
            (const auto& exec)
            {
                exec.template NVUpdate<T>
                (
                    sizeNV,
                    meanValueDevice,
                    meanValuePsi,
                    newValues
                );
            },
            exec_
        );
    }

    this->copy(newValues);
    deviceFixedValuePatchField<T>::updateCoeffs();

    return;
}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceFixedMeanPatchField<Foam::scalar>;
template class Foam::deviceFixedMeanPatchField<Foam::vector>;
template class Foam::deviceFixedMeanPatchField<Foam::tensor>;

// ************************************************************************* //
