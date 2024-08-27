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
	const double*   k,
	const double*   omega,
	const double*   y,
    const double    alphaOmega2,
	      double*   F1result
)
{
    // TENSOR OP REFERENCE
    // dev2 -> t - 2*sph(t);
    // sph -> 1.0/3.0*(t.xx() + t.yy() + t.zz());
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ti = idx; ti < size; ti += stride)

    {
    }

    return;
}


// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<class rhoField>
void Foam::cudakOmegaSSTBaseExecutor::F1
(
    scalar betaStar,
    const deviceVolScalarField& k,
    const deviceVolScalarField& omega,
	const deviceVolScalarField& y,
    const rhoField& rho,
    scalar alphaOmega2,
	tmp<deviceVolScalarField> F1result
) const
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
    const label internalSize = F1result().internalField().size();
    if (internalSize)
    {
    	if (typeid(rho) == typeid(geometricOneField))
    	{
            const int numBlocks = SET_NUM_BLOCKS(internalSize);
            cudaF1IncompressiblekOmegaSSTBase<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
            	internalSize,
                betaStar,
		    	k.internalField().cdata(),
		    	omega.internalField().cdata(),
		    	y.internalField().cdata(),
		    	alphaOmega2,
		    	F1result.ref().internalField().data()
            );
            CHECK_LAST_CUDA_ERROR();
    	}
    	else
    	{
    		Info << "Compressible case" << endl;
    		NotImplemented;
    	}
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //
template void Foam::cudakOmegaSSTBaseExecutor::F1<Foam::geometricOneField> (
    Foam::scalar betaStar,
    const Foam::deviceVolScalarField& k,
    const Foam::deviceVolScalarField& omega,
	const Foam::deviceVolScalarField& y,
    const Foam::geometricOneField& rho,
    Foam::scalar alphaOmega2,
	Foam::tmp<Foam::deviceVolScalarField> F1result) const;

// ************************************************************************* //
