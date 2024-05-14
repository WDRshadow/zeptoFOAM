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

#include "deviceFixedMeanPatchField.C"
#include "deviceField.H"
#include "kernels.H"
#include "deviceTransform.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template <typename T>
void Foam::deviceFixedMeanPatchField<T>::updateCoeffs
(
)
{
    if (this->updated())
    {
        return;
    }

    //const scalar t = this->db().time().timeOutputValue();
    //Type meanValue = meanValue_->value(t);
    // runtime selection not enabled
    T meanValue = this->meanValue_;

    deviceField<T> newValues(this->patchInternalField());
    const label nComps = pTraits<T>::nComponents;
    label sizeNV = newValues.size();
    double* newValuesPtr = reinterpret_cast<double*>(newValues.data());
    const deviceField<scalar>& magSf = this->mesh().magSf().boundaryField()[this->patch().index()];
    deviceField<scalar> meanValuePsiNum(nComps, Zero);
    scalar meanValuePsiDen = 0.0;
    for (label i=0; i<sizeNV; i++)
    {
        meanValuePsiDen +=  magSf[i];
        for (label j=0; j<nComps;j++)
        {
          meanValuePsiNum[j] +=  magSf[i]*newValuesPtr[i*nComps+j];
        }
    }

    reduce(meanValuePsiDen, sumOp<scalar>(), UPstream::msgType(), this->mesh().openFoamMesh().comm());
    for (label j=0; j<nComps;j++)
    {
       reduce(meanValuePsiNum[j], sumOp<scalar>(), UPstream::msgType(), this->mesh().openFoamMesh().comm());
    }
    deviceField<scalar> meanValuePsi(nComps, Zero);
    for (label j=0; j<nComps;j++)
    {
        meanValuePsi[j] = meanValuePsiNum[j] / meanValuePsiDen;
    }

    scalar magMVPsi = 0.0;
    for (label j=0; j<nComps;j++)
    {
        magMVPsi += meanValuePsi[j]*meanValuePsi[j];
    }
    magMVPsi = sqrt(magMVPsi);

    if (mag(meanValue) > SMALL && magMVPsi > 0.5*mag(meanValue))
    {
        for (label i=0; i<sizeNV; i++)
        {
            newValues[i] *= mag(meanValue)/magMVPsi;
        }
    }
    else
    {
        double* mvPtr;
        mvPtr = reinterpret_cast<double*>(&meanValue);
        for (label i=0; i<sizeNV; i++)
        {
            for (label j=0; j<nComps;j++)
            {
                newValuesPtr[i*nComps+j] += (mvPtr[j] - meanValuePsi[j]);
            }
        }
    }

    this->operator==(newValues);

    deviceFixedValuePatchField<T>::updateCoeffs();
}

// ************************************************************************* //
