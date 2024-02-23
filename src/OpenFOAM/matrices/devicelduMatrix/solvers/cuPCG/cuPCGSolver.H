/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2023 OpenCFD Ltd.
    Copyright (C) 2023      Cineca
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
    Foam::cuPCGSolver

Description
     Lorem ipsum.

SourceFiles
    cuPCGSolver.H
    cuPCGSolver.C


\*---------------------------------------------------------------------------*/

#ifndef Foam_cuPCGSolver_H
#define Foam_cuPCGSolver_H

// CUDA
// #include <cuda_runtime.h>

// cuPCG
#include <cusparse.h>
#include <cuda_runtime_api.h>
#include <cuda_runtime.h>

#include "word.H"
#include "scalar.H"
#include "label.H"
#include "IOstreams.H"
#include "deviceCsrMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations


/*---------------------------------------------------------------------------*\
                           Class cuPCGSolver Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField>
class cuPCGSolver
{
    public:

        /** \brief Default constructor */
        cuPCGSolver() = default;

        /** \brief Destructor */
        ~cuPCGSolver();

        /** \brief Initialize a AmgXSolver instance */
        void initialize();

        /** \brief Finalize this instance. */
        void finalize();

        /** \brief Set up the matrix used by HPPCG. */
        void setOperator
        (
            const deviceCsrMatrix<deviceField>& matrix
        );

        /** \brief Re-sets up an existing AmgX matrix. */
        void updateOperator
        (
            const deviceCsrMatrix<deviceField>& matrix
        );

        /** \brief  Solve the linear system.
         *
         * \p p vector will be used as an initial guess and will be updated to the
         * solution by the end of solving.
         *
         * For cases that use more MPI processes than the number of GPUs, this
         * function will do data gathering before solving and data scattering
         * after the solving.
         *
         * \param pscalar [in, out] The unknown array.
         * \param bscalar [in] The RHS array.
         */
        /*void solve
        (
            deviceField<Foam::scalar>& psi,
            const deviceField<Foam::scalar>& source,
            const direction cmpt,
            deviceCsrMatrix<deviceField>& matrix,
            solverPerformance& solverPerf
        );*/

        /** \brief Create a cuSparse dense vector descriptor.
         * 
         * \param xVec [in] vector that multiply the matrix.
         * \param yVec [in, out] result vector.
         */
        void cspSpMV
        (
            const deviceField<Foam::scalar>& xVec,
            deviceField<Foam::scalar>& yVec
        );


    private:

        /** \brief Current count of AmgXSolver instances.
         *
         * This static variable is used to count the number of instances. The
         * fisrt instance is responsable for initializing AmgX library and the
         * resource instance.
         */
        static label            count;

        /** \brief A flag indicating if this instance has been initialized. */
        bool                    isInitialised = false;

        /** \brief Cusparse handle object. */
        cusparseHandle_t        cspHandle;

        /** \brief Cusparse matrix descriptive object. */
        cusparseSpMatDescr_t    cspA;

        /** \brief Cusparse dense vector descriptive object. */
        cusparseDnVecDescr_t    cspXvec;

        /** \brief Cusparse dense vector descriptive object. */
        cusparseDnVecDescr_t    cspYvec;

        /** \brief Local vector of matrix value */
        double *                d_values;

        /** \brief Local vector of matrix ownerStart */
        int32_t *               d_ownStart;

        /** \brief Local vector of matrix columbIndeces */
        int32_t *               d_colInd;

        /** \brief Local vector of X vector */
        double *                d_xVec;

        /** \brief Local vector of y vector */
        double *                d_yVec;

        /** \brief Cusparse buffer */
        void *                  buffer = nullptr;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif



// ************************************************************************* //

