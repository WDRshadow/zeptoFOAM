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

#include "devicefvm.H"
#include "devicefvc.H"
#include "deviceWALE.C"
#include "kernels.H"
#include "deviceTransform.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //
Foam::tmp<Foam::deviceVolumeField<Foam::tensor>> Foam::deviceWALE::Sd
(
    const deviceVolumeField<tensor>& gradU
) const
{
           //Tensor & Tensor operator reference
        //t1.xx()*t2.xx() + t1.xy()*t2.yx() + t1.xz()*t2.zx(),
        //t1.xx()*t2.xy() + t1.xy()*t2.yy() + t1.xz()*t2.zy(),
        //t1.xx()*t2.xz() + t1.xy()*t2.yz() + t1.xz()*t2.zz(),

        //t1.yx()*t2.xx() + t1.yy()*t2.yx() + t1.yz()*t2.zx(),
        //t1.yx()*t2.xy() + t1.yy()*t2.yy() + t1.yz()*t2.zy(),
        //t1.yx()*t2.xz() + t1.yy()*t2.yz() + t1.yz()*t2.zz(),

        //t1.zx()*t2.xx() + t1.zy()*t2.yx() + t1.zz()*t2.zx(),
        //t1.zx()*t2.xy() + t1.zy()*t2.yy() + t1.zz()*t2.zy(),
        //t1.zx()*t2.xz() + t1.zy()*t2.yz() + t1.zz()*t2.zz()

        //const Cmpt sph(tr(t)/3.0);
        //t.xx() - sph, 0.5*(t.xy() + t.yx()), 0.5*(t.xz() + t.zx()),
        //              t.yy() - sph,          0.5*(t.yz() + t.zy()),
        //                                     t.zz() - sph

    tmp<deviceVolumeField<tensor>> sdVf(new deviceVolumeField<tensor>("sd", gradU.mesh(), tensor()));
    double* sd = reinterpret_cast<double*>(sdVf.ref().internalField().data());
    const double* gU = reinterpret_cast<const double*>(gradU.internalField().cdata());
    for (label ti=0; ti<sdVf.ref().internalField().size(); ti++)
    {

        // We only define components locally
        scalar txx = gU[ti*9+0]*gU[ti*9+0] + gU[ti*9+1]*gU[ti*9+3] + gU[ti*9+2]*gU[ti*9+6];
        scalar txy = gU[ti*9+0]*gU[ti*9+1] + gU[ti*9+1]*gU[ti*9+4] + gU[ti*9+2]*gU[ti*9+7];
        scalar txz = gU[ti*9+0]*gU[ti*9+2] + gU[ti*9+1]*gU[ti*9+5] + gU[ti*9+2]*gU[ti*9+8];

        scalar tyx = gU[ti*9+3]*gU[ti*9+0] + gU[ti*9+4]*gU[ti*9+3] + gU[ti*9+5]*gU[ti*9+6];
        scalar tyy = gU[ti*9+3]*gU[ti*9+1] + gU[ti*9+4]*gU[ti*9+4] + gU[ti*9+5]*gU[ti*9+7];
        scalar tyz = gU[ti*9+3]*gU[ti*9+2] + gU[ti*9+4]*gU[ti*9+5] + gU[ti*9+5]*gU[ti*9+8];

        scalar tzx = gU[ti*9+6]*gU[ti*9+0] + gU[ti*9+7]*gU[ti*9+3] + gU[ti*9+8]*gU[ti*9+6];
        scalar tzy = gU[ti*9+6]*gU[ti*9+1] + gU[ti*9+7]*gU[ti*9+4] + gU[ti*9+8]*gU[ti*9+7];
        scalar tzz = gU[ti*9+6]*gU[ti*9+2] + gU[ti*9+7]*gU[ti*9+5] + gU[ti*9+8]*gU[ti*9+8];

        sd[ti*9+0] = txx - (txx+tyy+tzz)/3.0;
        sd[ti*9+1] = 0.5*(txy+tyx);
        sd[ti*9+2] = 0.5*(txz+tzx);
        sd[ti*9+4] = tyy - (txx+tyy+tzz)/3.0;
        sd[ti*9+5] = 0.5*(tyz+tzy);
        sd[ti*9+8] = tzz - (txx+tyy+tzz)/3.0;
    }


    label nPatches = sdVf().boundaryField().numPatches();
    for (label patchi=0; patchi<nPatches; patchi++)
    {
        double* sdB = reinterpret_cast<double*>(sdVf.ref().boundaryField()[patchi].data());
        const double* gUB = reinterpret_cast<const double*>(gradU.boundaryField()[patchi].cdata());
        for (label ti=0; ti<sdVf.ref().boundaryField()[patchi].size(); ti++)
        {

            // We only define components locally
            scalar txx = gUB[ti*9+0]*gUB[ti*9+0] + gUB[ti*9+1]*gUB[ti*9+3] + gUB[ti*9+2]*gUB[ti*9+6];
            scalar txy = gUB[ti*9+0]*gUB[ti*9+1] + gUB[ti*9+1]*gUB[ti*9+4] + gUB[ti*9+2]*gUB[ti*9+7];
            scalar txz = gUB[ti*9+0]*gUB[ti*9+2] + gUB[ti*9+1]*gUB[ti*9+5] + gUB[ti*9+2]*gUB[ti*9+8];

            scalar tyx = gUB[ti*9+3]*gUB[ti*9+0] + gUB[ti*9+4]*gUB[ti*9+3] + gUB[ti*9+5]*gUB[ti*9+6];
            scalar tyy = gUB[ti*9+3]*gUB[ti*9+1] + gUB[ti*9+4]*gUB[ti*9+4] + gUB[ti*9+5]*gUB[ti*9+7];
            scalar tyz = gUB[ti*9+3]*gUB[ti*9+2] + gUB[ti*9+4]*gUB[ti*9+5] + gUB[ti*9+5]*gUB[ti*9+8];

            scalar tzx = gUB[ti*9+6]*gUB[ti*9+0] + gUB[ti*9+7]*gUB[ti*9+3] + gUB[ti*9+8]*gUB[ti*9+6];
            scalar tzy = gUB[ti*9+6]*gUB[ti*9+1] + gUB[ti*9+7]*gUB[ti*9+4] + gUB[ti*9+8]*gUB[ti*9+7];
            scalar tzz = gUB[ti*9+6]*gUB[ti*9+2] + gUB[ti*9+7]*gUB[ti*9+5] + gUB[ti*9+8]*gUB[ti*9+8];

            sdB[ti*9+0] = txx - (txx+tyy+tzz)/3.0;
            sdB[ti*9+1] = 0.5*(txy+tyx);
            sdB[ti*9+2] = 0.5*(txz+tzx);
            sdB[ti*9+4] = tyy - (txx+tyy+tzz)/3.0;
            sdB[ti*9+5] = 0.5*(tyz+tzy);
            sdB[ti*9+8] = tzz - (txx+tyy+tzz)/3.0;
        }
    }
    return sdVf;
    //return devSymm(gradU & gradU);
}

Foam::tmp<Foam::deviceVolumeField<Foam::scalar>> Foam::deviceWALE::k
(
    const deviceVolumeField<tensor>& gradU
) const
{
    // magSqr(tensorField)
      //  magSqr(st.xx()) + 2*magSqr(st.xy()) + 2*magSqr(st.xz())
      //                  +   magSqr(st.yy()) + 2*magSqr(st.yz())
      //                                      +   magSqr(st.zz())
    // SYMM (tensor)
    //        t.xx(), 0.5*(t.xy() + t.yx()), 0.5*(t.xz() + t.zx()),
    //                t.yy(),                0.5*(t.yz() + t.zy()),
    //                                       t.zz()

    tmp<deviceVolumeField<scalar>> magSqrSdVf(new deviceVolumeField<scalar>("magSqrSd", gradU.mesh(), 0.0));
    tmp<deviceVolumeField<scalar>> magSqrSymmGU(new deviceVolumeField<scalar>("magSqrSymmGU", gradU.mesh(), 0.0));
    tmp<deviceVolumeField<tensor>> sdVf(Sd(gradU));

    const double* sd = reinterpret_cast<const double*>(sdVf().internalField().cdata());
    double* magSqrSd = magSqrSdVf.ref().internalField().data();

    const double* gUInt = reinterpret_cast<const double*>(gradU.internalField().cdata());
    double* magSqrSymmGUInt = magSqrSymmGU.ref().internalField().data();

    for (label ti=0; ti<magSqrSdVf().internalField().size(); ti++)
       {
       magSqrSd[ti] = magSqr(sd[9*ti+0]) + 2*magSqr(sd[9*ti+1]) + 2*magSqr(sd[9*ti+2])
                                         +   magSqr(sd[9*ti+4]) + 2*magSqr(sd[9*ti+5])
                                                                +   magSqr(sd[9*ti+8]);

       magSqrSymmGUInt[ti] = magSqr(gUInt[9*ti+0])
                             + 2*magSqr(0.5*(gUInt[9*ti+1] + gUInt[9*ti+3]))
                             + 2*magSqr(0.5*(gUInt[9*ti+2]+gUInt[9*ti+6]))
                             +   magSqr(gUInt[9*ti+4])
                             + 2*magSqr(0.5*(gUInt[9*ti+5]+gUInt[9*ti+7]))
                             +   magSqr(gUInt[9*ti+8]);
    }

    label nPatches = sdVf().boundaryField().numPatches();
    for (label patchi=0; patchi<nPatches; patchi++)
    {
        const double* sdB = reinterpret_cast<const double*>(sdVf().boundaryField()[patchi].cdata());
        double* magSqrSdB = magSqrSdVf.ref().boundaryField()[patchi].data();

        const double* gUBou = reinterpret_cast<const double*>(gradU.boundaryField()[patchi].cdata());
        double* magSqrSymmGUBou = magSqrSymmGU.ref().boundaryField()[patchi].data();

        for (label tbi=0; tbi<sdVf().boundaryField()[patchi].size(); tbi++)
        {
            magSqrSdB[tbi] = magSqr(sdB[9*tbi+0]) + 2*magSqr(sdB[9*tbi+1]) + 2*magSqr(sdB[9*tbi+2])
                                                  +   magSqr(sdB[9*tbi+4]) + 2*magSqr(sdB[9*tbi+5])
                                                                           +   magSqr(sdB[9*tbi+8]);

            magSqrSymmGUBou[tbi] = magSqr(gUBou[9*tbi+0])
                                  + 2*magSqr(0.5*(gUBou[9*tbi+1] + gUBou[9*tbi+3]))
                                  + 2*magSqr(0.5*(gUBou[9*tbi+2]+gUBou[9*tbi+6]))
                                  +   magSqr(gUBou[9*tbi+4])
                                  + 2*magSqr(0.5*(gUBou[9*tbi+5]+gUBou[9*tbi+7]))
                                  +   magSqr(gUBou[9*tbi+8]);
        }
    }

    tmp<deviceVolumeField<scalar>> kRet(new deviceVolumeField<scalar>("kRet", gradU.mesh(), 0.0));
    double* kRetInt= kRet.ref().internalField().data();
    const double* magSqrSdInt = magSqrSdVf().internalField().cdata();
    const double* deltaInt = this->delta().internalField().cdata();
    for (label ti=0; ti<kRet().internalField().size(); ti++)
    {
        kRetInt[ti] = sqr(sqr(Cw_)*deltaInt[ti]/Ck_)*
        (
            pow3(magSqrSdInt[ti])
            /(
                sqr
                (
                      pow(magSqrSymmGUInt[ti],5.0/2.0)
                    + pow(magSqrSdInt[ti],5.0/4.0)
                )
                + SMALL
            )
        );
    }

    for (label patchi=0; patchi<nPatches; patchi++)
    {
        double* kRetBou= kRet.ref().boundaryField()[patchi].data();
        const double* magSqrSdBou = magSqrSdVf().boundaryField()[patchi].cdata();
        const double* deltaBou = this->delta().boundaryField()[patchi].cdata();
        const double* magSqrSymmGUBou = magSqrSymmGU().boundaryField()[patchi].cdata();
        for (label tbi=0; tbi<kRet().boundaryField()[patchi].size(); tbi++)
        {
            kRetBou[tbi] = sqr(sqr(Cw_)*deltaBou[tbi]/Ck_)*
            (
                pow3(magSqrSdBou[tbi])
                /(
                    sqr
                    (
                          pow(magSqrSymmGUBou[tbi],5.0/2.0)
                        + pow(magSqrSdBou[tbi],5.0/4.0)
                    )
                    + SMALL
                )
            );
        }
    }

    return kRet;
}

Foam::tmp<Foam::deviceFvMatrix<Foam::vector>> Foam::deviceWALE::divDevReff
(
    const deviceVolumeField<vector>& U
)
{
    deviceVolumeField<tensor> divArg("(nuEff*dev2(T(grad(U))))", U.mesh(), tensor());
    tmp<deviceVolumeField<scalar>> nuEff(this->nuEff());
    const tmp<deviceVolumeField<tensor>> gradU(devicefvc::grad(U));
    label internalSize = U.internalField().size();
    label numPatches = U.boundaryField().numPatches();

    deviceField<tensor>& divArgInt = divArg.internalField();
    const deviceField<scalar>& nuEffInt = nuEff().internalField();
    const deviceField<tensor>& gradUInt = gradU().internalField();
    for (label inti=0; inti<internalSize; inti++)
    {
        divArgInt[inti] = nuEffInt[inti]*dev2(T(gradUInt[inti]));
    }

    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        deviceField<tensor>& divArgBou = divArg.boundaryField()[patchi];
        const deviceField<scalar>& nuEffBou = nuEff().boundaryField()[patchi];
        const deviceField<tensor>& gradUBou = gradU().boundaryField()[patchi];
        for (label boui=0; boui<divArgBou.size(); boui++)
        {
            divArgBou[boui] = nuEffBou[boui]*dev2(T(gradUBou[boui]));
        }
    }
    return
    (
      - devicefvc::div(divArg)
      - devicefvm::laplacian(this->nuEff()(), U)
      //- devicefvc::div(this->nuEff()*dev2(T(devicefvc::grad(U))))
      //- devicefvm::laplacian(this->nuEff(), U)
    );
}

void Foam::deviceWALE::correctNut()
{
    const tmp<deviceVolumeField<scalar>> k(this->k(devicefvc::grad(this->U_)));

    double* nutIntPtr = this->nut_.internalField().data();
    const double* deltaIntPtr = this->delta().internalField().cdata();
    const double* kIntPtr = k().internalField().cdata();
    for (int i=0; i<this->nut_.internalField().size(); i++)
    {
        nutIntPtr[i] = Ck_*deltaIntPtr[i]*sqrt(kIntPtr[i]);
    }

    label numPatches = k().boundaryField().numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        double* nutBouPtr = this->nut_.boundaryField()[patchi].data();
        const double* deltaBouPtr = this->delta().boundaryField()[patchi].cdata();
        const double* kBouPtr = k().boundaryField()[patchi].cdata();

        for (int j=0; j<this->nut_.boundaryField()[patchi].size(); j++)
        {
            nutBouPtr[j] = Ck_*deltaBouPtr[j]*sqrt(kBouPtr[j]);
        }
    }
    //this->nut_ = Ck_*this->delta()*sqrt(this->k(fvc::grad(this->U_)));
    this->nut_.correctBoundaryConditions();

    // Does nothing (check incompressibleTurbulenceModel.H)
    //BasicTurbulenceModel::correctNut();
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

// ************************************************************************* //
