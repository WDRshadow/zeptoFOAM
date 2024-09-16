/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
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

#include "cudaError.H"
#include "cudakOmegaSSTBaseExecutor.H"
#include "geometricOneField.H"
#include "deviceGeometricField.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaF1IncompressiblekOmegaSSTBase
(
    const int       size,
    const double    betaStar,
    const double*   cdkOmega,
    const double*   k,
    const double*   mu,
    const double*   omega,
    const double*   y,
    const double    alphaOmega2,
          double*   F1result
)
{
    //tmp<volScalarField> CDkOmegaPlus = max
    //(
    //    CDkOmega,
    //    dimensionedScalar(dimless/sqr(dimTime), 1.0e-10)
    //);

    //tmp<volScalarField> arg1 = min
    //(
    //    min
    //    (
    //        max
    //        (
    //            (scalar(1)/betaStar_)*sqrt(k_)/(omega_*y_),
    //            scalar(500)*(this->mu()/this->rho_)/(sqr(y_)*omega_)
    //        ),
    //        (4*alphaOmega2_)*k_/(CDkOmegaPlus*sqr(y_))
    //    ),
    //    scalar(10)
    //);

    //return tanh(pow4(arg1));
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ti = idx; ti < size; ti += stride)
    {
        F1result[ti] = tanh(pow(
            min
            (
                min
                (
                    max
                    (
                        (1.0/betaStar)*sqrt(k[ti])/(omega[ti]*y[ti]),
                        500.0*mu[ti]/(y[ti]*y[ti]*omega[ti])
                    ),
                    4*alphaOmega2*k[ti]/(max(cdkOmega[ti],1.0e-10)*y[ti]*y[ti])
                ),
                10.0
            )
        ,4));
    }

    return;
}

__global__
void cudaF2IncompressiblekOmegaSSTBase
(
    const int       size,
    const double    betaStar,
    const double*   k,
    const double*   mu,
    const double*   omega,
    const double*   y,
          double*   F2result
)
{
    //tmp<volScalarField> arg2 = min
    //(
    //    max
    //    (
    //        (scalar(2)/betaStar_)*sqrt(k_)/(omega_*y_),
    //        scalar(500)*(this->mu()/this->rho_)/(sqr(y_)*omega_)
    //    ),
    //    scalar(100)
    //);

    //return tanh(sqr(arg2));
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ti = idx; ti < size; ti += stride)
    {
        F2result[ti] = tanh(pow(
            min
            (
                max
                (
                    (2.0/betaStar)*sqrt(k[ti])/(omega[ti]*y[ti]),
                    500.0*mu[ti]/(y[ti]*y[ti]*omega[ti])
                ),
                100.0
            )
        ,2));
    }

    return;
}

__global__
void cudaF3IncompressiblekOmegaSSTBase
(
    const int       size,
    const double*   mu,
    const double*   omega,
    const double*   y,
          double*   F3result
)
{
    //tmp<volScalarField> arg3 = min
    //(
    //    150*(this->mu()/this->rho_)/(omega_*sqr(y_)),
    //    scalar(10)
    //);

    //return 1 - tanh(pow4(arg3));
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ti = idx; ti < size; ti += stride)
    {
        F3result[ti] = 1 - tanh(pow(
            min
            (
                150.0*mu[ti]/(y[ti]*y[ti]*omega[ti]),
                10.0
            )
        ,4));
    }

    return;
}

__global__
void cudaS2kOmegaSSTBase
(
    const int            sizeFld,
    const double * const gradU,
          double * const S2result
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ti = idx; ti < sizeFld; ti += stride)

    {
       S2result[ti] =   2*(pow(gradU[9*ti+0],2)
                        + 2*pow(0.5*(gradU[9*ti+1] + gradU[9*ti+3]),2)
                        + 2*pow(0.5*(gradU[9*ti+2]+gradU[9*ti+6]),2)
                        +   pow(gradU[9*ti+4],2)
                        + 2*pow(0.5*(gradU[9*ti+5]+gradU[9*ti+7]),2)
                        +   pow(gradU[9*ti+8],2));
    }
    return;
}

__global__
void cudaGbyNu0kOmegaSSTBase
(
    const int            sizeFld,
    const double * const gradU,
          double * const result
)
{
    //    gradU() && devTwoSymm(gradU())
    //devTwoSimm
    //    2*t.xx() - sph,    (t.xy() + t.yx()),  (t.xz() + t.zx()),
    //    (t.xy() + t.yx()), 2*t.yy() - sph,     (t.yz() + t.zy()),
    //    (t.xz() + t.zx()), (t.yz() + t.zy()),  2*t.zz() - sph
    // where sph = 1/3(txx + tyy + tzz)
    // &&
    //    st1.xx()*t2.xx() + st1.xy()*t2.xy() + st1.xz()*t2.xz() +
    //    st1.xy()*t2.yx() + st1.yy()*t2.yy() + st1.yz()*t2.yz() +
    //    st1.xz()*t2.zx() + st1.yz()*t2.zy() + st1.zz()*t2.zz()
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ti = idx; ti < sizeFld; ti += stride)

    {
       double sph = 2.0*(gradU[9*ti+0] + gradU[9*ti+4] + gradU[9*ti+8])/3.0;
       result[ti] =   gradU[9*ti+0] * (2*gradU[9*ti+0] - sph) +
                      gradU[9*ti+1] * (gradU[9*ti+1] + gradU[9*ti+3]) +
                      gradU[9*ti+2] * (gradU[9*ti+2] + gradU[9*ti+6]) +
                      gradU[9*ti+3] * (gradU[9*ti+3] + gradU[9*ti+1]) +
                      gradU[9*ti+4] * (2*gradU[9*ti+4] - sph) +
                      gradU[9*ti+5] * (gradU[9*ti+5] + gradU[9*ti+7]) +
                      gradU[9*ti+6] * (gradU[9*ti+6] + gradU[9*ti+2]) +
                      gradU[9*ti+7] * (gradU[9*ti+7] + gradU[9*ti+5]) +
                      gradU[9*ti+8] * (2*gradU[9*ti+8] - sph);
    }
    return;
}

__global__
void cudaGbyNukOmegaSSTBase
(
    const int            sizeFld,
    const double         a1,
    const double         b1,
    const double         c1,
    const double         betaStar,
    const double * const GbyNu0,
    const double * const F2,
    const double * const S2,
    const double * const omega,
          double * const result
)
{
    //return min
    //(
    //    GbyNu0,
    //    (c1_/a1_)*betaStar_*omega_()*max(a1_*omega_(), b1_*F2*sqrt(S2))
    //);
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ti = idx; ti < sizeFld; ti += stride)

    {
       result[ti] = min(GbyNu0[ti],
                    (c1/a1)*betaStar*omega[ti]*max(a1*omega[ti],b1*F2[ti]*sqrt(S2[ti])));
    }
    return;
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<class rhoField>
void Foam::cudakOmegaSSTBaseExecutor::F1
(
    scalar betaStar,
    const deviceVolScalarField& cdkOmega,
    const deviceVolScalarField& k,
    const deviceVolScalarField& mu,
    const deviceVolScalarField& omega,
    const deviceVolScalarField& y,
    const rhoField& rho,
    scalar alphaOmega2,
    tmp<deviceVolScalarField> F1result
) const
{
    if (typeid(rho) == typeid(geometricOneField))
    {
        label size = F1result().internalField().size();
        if (size)
        {
                const int numBlocks = SET_NUM_BLOCKS(size);
                cudaF1IncompressiblekOmegaSSTBase<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    size,
                    betaStar,
                    cdkOmega.internalField().cdata(),
                    k.internalField().cdata(),
                    mu.internalField().cdata(),
                    omega.internalField().cdata(),
                    y.internalField().cdata(),
                    alphaOmega2,
                    F1result.ref().internalField().data()
                );
                CHECK_LAST_CUDA_ERROR();
        }
        const label numPatches = F1result.cref().boundaryField().numPatches();
        for (label patchi = 0; patchi < numPatches; patchi++)
        {
            size = F1result.cref().boundaryField()[patchi].size();
            if (size)
            {
                int numBlocks = SET_NUM_BLOCKS(size);
                cudaF1IncompressiblekOmegaSSTBase<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    size,
                    betaStar,
                    cdkOmega.boundaryField()[patchi].cdata(),
                    k.boundaryField()[patchi].cdata(),
                    mu.boundaryField()[patchi].cdata(),
                    omega.boundaryField()[patchi].cdata(),
                    y.boundaryField()[patchi].cdata(),
                    alphaOmega2,
                    F1result.ref().boundaryField()[patchi].data()
                );
                CHECK_LAST_CUDA_ERROR();
            }
        }
    }
    else
    {
        Info << "Compressible case" << endl;
        NotImplemented;
    }
    return;
}

template<class rhoField>
void Foam::cudakOmegaSSTBaseExecutor::F2
(
    scalar betaStar,
    const deviceVolScalarField& k,
    const deviceVolScalarField& mu,
    const deviceVolScalarField& omega,
    const deviceVolScalarField& y,
    const rhoField& rho,
    tmp<deviceVolScalarField> F2result
) const
{
    if (typeid(rho) == typeid(geometricOneField))
    {
        label size = F2result().internalField().size();
        if (size)
        {
                const int numBlocks = SET_NUM_BLOCKS(size);
                cudaF2IncompressiblekOmegaSSTBase<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    size,
                    betaStar,
                    k.internalField().cdata(),
                    mu.internalField().cdata(),
                    omega.internalField().cdata(),
                    y.internalField().cdata(),
                    F2result.ref().internalField().data()
                );
                CHECK_LAST_CUDA_ERROR();
        }
        const label numPatches = F2result.cref().boundaryField().numPatches();
        for (label patchi = 0; patchi < numPatches; patchi++)
        {
            size = F2result.cref().boundaryField()[patchi].size();
            if (size)
            {
                int numBlocks = SET_NUM_BLOCKS(size);
                cudaF2IncompressiblekOmegaSSTBase<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    size,
                    betaStar,
                    k.boundaryField()[patchi].cdata(),
                    mu.boundaryField()[patchi].cdata(),
                    omega.boundaryField()[patchi].cdata(),
                    y.boundaryField()[patchi].cdata(),
                    F2result.ref().boundaryField()[patchi].data()
                );
                CHECK_LAST_CUDA_ERROR();
            }
        }
    }
    else
    {
        Info << "Compressible case" << endl;
        NotImplemented;
    }
    return;
}

template<class rhoField>
void Foam::cudakOmegaSSTBaseExecutor::F3
(
    const deviceVolScalarField& mu,
    const deviceVolScalarField& omega,
    const deviceVolScalarField& y,
    const rhoField& rho,
    tmp<deviceVolScalarField> F3result
) const
{
    if (typeid(rho) == typeid(geometricOneField))
    {
        label size = F3result().internalField().size();
        if (size)
        {
                const int numBlocks = SET_NUM_BLOCKS(size);
                cudaF3IncompressiblekOmegaSSTBase<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    size,
                    mu.internalField().cdata(),
                    omega.internalField().cdata(),
                    y.internalField().cdata(),
                    F3result.ref().internalField().data()
                );
                CHECK_LAST_CUDA_ERROR();
        }
        const label numPatches = F3result.cref().boundaryField().numPatches();
        for (label patchi = 0; patchi < numPatches; patchi++)
        {
            size = F3result.cref().boundaryField()[patchi].size();
            if (size)
            {
                int numBlocks = SET_NUM_BLOCKS(size);
                cudaF3IncompressiblekOmegaSSTBase<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    size,
                    mu.boundaryField()[patchi].cdata(),
                    omega.boundaryField()[patchi].cdata(),
                    y.boundaryField()[patchi].cdata(),
                    F3result.ref().boundaryField()[patchi].data()
                );
                CHECK_LAST_CUDA_ERROR();
            }
        }
    }
    else
    {
        Info << "Compressible case" << endl;
        NotImplemented;
    }
    return;
}


void Foam::cudakOmegaSSTBaseExecutor::S2
(
    const deviceVolTensorField& gradU,
    tmp<deviceVolScalarField> S2result
) const
{
    label size = gradU.internalField().size();
    if (size)
    {
        int numBlocks = SET_NUM_BLOCKS(size);
        cudaS2kOmegaSSTBase<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            reinterpret_cast<const double*>(gradU.internalField().cdata()),
            S2result.ref().internalField().data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    const label numPatches = gradU.boundaryField().numPatches();
    for (label patchi = 0; patchi < numPatches; patchi++)
    {
        size = gradU.boundaryField()[patchi].size();
        if (size)
        {
            int numBlocks = SET_NUM_BLOCKS(size);
            cudaS2kOmegaSSTBase<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                size,
                reinterpret_cast<const double*>(gradU.boundaryField()[patchi].cdata()),
                S2result.ref().boundaryField()[patchi].data()
            );
            CHECK_LAST_CUDA_ERROR();
        }
    }
    return;
}

void Foam::cudakOmegaSSTBaseExecutor::GbyNu0
(
    const deviceVolTensorField& gradU,
    tmp<deviceScalarField> GbyNu0result
) const
{
    label size = gradU.internalField().size();
    if (size)
    {
        int numBlocks = SET_NUM_BLOCKS(size);
        cudaGbyNu0kOmegaSSTBase<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            reinterpret_cast<const double*>(gradU.internalField().cdata()),
            GbyNu0result.ref().data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

void Foam::cudakOmegaSSTBaseExecutor::GbyNu
(
    const deviceScalarField& GbyNu0,
    const deviceScalarField& F2,
    const deviceScalarField& S2,
    const deviceVolScalarField& omega,
    scalar a1,
    scalar b1,
    scalar c1,
    scalar betaStar,
    tmp<deviceScalarField> GbyNuresult
) const
{
    label size = GbyNu0.size();
    if (size)
    {
        int numBlocks = SET_NUM_BLOCKS(size);
        cudaGbyNukOmegaSSTBase<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            a1,
            b1,
            c1,
            betaStar,
            reinterpret_cast<const double*>(GbyNu0.cdata()),
            reinterpret_cast<const double*>(F2.cdata()),
            reinterpret_cast<const double*>(S2.cdata()),
            reinterpret_cast<const double*>(omega.internalField().cdata()),
            GbyNuresult.ref().data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

template void Foam::cudakOmegaSSTBaseExecutor::F1<Foam::geometricOneField> (
    Foam::scalar betaStar,
    const Foam::deviceVolScalarField& cdkOmega,
    const Foam::deviceVolScalarField& k,
    const Foam::deviceVolScalarField& mu,
    const Foam::deviceVolScalarField& omega,
    const Foam::deviceVolScalarField& y,
    const Foam::geometricOneField& rho,
    Foam::scalar alphaOmega2,
    Foam::tmp<Foam::deviceVolScalarField> F1result) const;

template void Foam::cudakOmegaSSTBaseExecutor::F2<Foam::geometricOneField> (
    Foam::scalar betaStar,
    const Foam::deviceVolScalarField& k,
    const Foam::deviceVolScalarField& mu,
    const Foam::deviceVolScalarField& omega,
    const Foam::deviceVolScalarField& y,
    const Foam::geometricOneField& rho,
    Foam::tmp<Foam::deviceVolScalarField> F2result) const;

template void Foam::cudakOmegaSSTBaseExecutor::F3<Foam::geometricOneField> (
    const Foam::deviceVolScalarField& mu,
    const Foam::deviceVolScalarField& omega,
    const Foam::deviceVolScalarField& y,
    const Foam::geometricOneField& rho,
    Foam::tmp<Foam::deviceVolScalarField> F3result) const;

// ************************************************************************* //
