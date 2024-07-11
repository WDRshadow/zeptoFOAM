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

#ifndef unitTestTools_H
#define unitTestTools_H

#define UNIT_TEST_TOLERANCE 7.105427357601002e-15

#define InfoIfVerbose \
    if (verbose)      \
        Info
#define printfIfVerbose( ... ) \
    if (verbose)               \
        printf( __VA_ARGS__ )


void checkVerbosity(int& argc, char *argv[], bool& verbose, bool& amgxTest)
{
    verbose = false;
    amgxTest = false;
    for (int ii=0; ii < argc; ii++)
    {
        Info << word(argv[ii]) << endl;
        if (word(argv[ii]) == "-v" || word(argv[ii]) == "-verbose")
        {
            verbose = true;
            for (int jj=(argc - 2) ; jj >= ii; jj--)
            {
                argv[jj] = argv[jj + 1];
            }
            argc--;
            ii--;
        }
        if (word(argv[ii]) == "-am" || word(argv[ii]) == "-amgx")
        {
            amgxTest = true;
            for (int jj=(argc - 2) ; jj >= ii; jj--)
            {
                argv[jj] = argv[jj + 1];
            }
            argc--;
            ii--;
        }
    }
    return;
}

inline bool testPassed(scalar difference, scalar value1, scalar value2 = 0, scalar tolerance = UNIT_TEST_TOLERANCE)
{
    scalar value = std::max(std::abs(value1), std::abs(value2)) + tolerance;
    return (std::abs(difference) / value) <= tolerance;
}

inline word testPassedWord(scalar difference, scalar value1, scalar value2 = 0, scalar tolerance = UNIT_TEST_TOLERANCE)
{
    if (testPassed(difference, value1, value2, tolerance))
        return word("PASS");
    else
        return word("FAIL");
}

inline word parallelString()
{
    if (UPstream::parRun())
    {
        word procNum = std::to_string(UPstream::myProcNo()+1);
        return word(" (process ") + procNum + word(") ");
    }
    else
    {
        return word("");
    }
}

template<class T>
inline void compareDeviceFields
(
    const T* hstField,
    const deviceField<T>& devField,
    const label numValues,
    const word testName,
    const bool verbose = false,
    const word devName = "zeptoFOAM",
    const word hstName = " OpenFOAM",
    const double relErrTol = 1.0 / (1<<29)
)
{
    T* devFieldPtr;
    scalar  fldError = 0;
    scalar  hstL2Norm = 0;
    scalar  devL2Norm = 0;
    printfIfVerbose("\tChecking %s: \n", testName.c_str());
    devFieldPtr = new T[numValues];
    devField.copyOut(devFieldPtr);
    const label nComps = pTraits<T>::nComponents;
    const scalar* devFieldCmptPtr = reinterpret_cast<const scalar*>(devFieldPtr);
    const scalar* hstFieldCmptPtr = reinterpret_cast<const scalar*>(hstField);
    for (label ii = 0; ii < numValues; ++ii)
    {
        scalar hstL2NormCmpt = 0.0;
        scalar devL2NormCmpt = 0.0;
        scalar fldErrorCmpt = 0.0;
        for (label cmpt = 0; cmpt < nComps; ++cmpt)
        {
            hstL2NormCmpt += std::pow(hstFieldCmptPtr[nComps*ii + cmpt], 2);
            devL2NormCmpt += std::pow(devFieldCmptPtr[nComps*ii + cmpt], 2);
            fldErrorCmpt  += std::pow(devFieldCmptPtr[nComps*ii + cmpt]
                                    - hstFieldCmptPtr[nComps*ii + cmpt], 2);
        }
        if (ii == 0) Info << "\t\t" << endl; // Without this printout the variables inexplicably become zero
        hstL2Norm += std::sqrt(hstL2NormCmpt);
        devL2Norm += std::sqrt(devL2NormCmpt);
        fldError  += std::sqrt(fldErrorCmpt);
    }
    printfIfVerbose("\t\t%18s (L1 Norm): %23.16e\n", hstName.c_str(), hstL2Norm);
    printfIfVerbose("\t\t%18s (L1 Norm): %23.16e\n", devName.c_str(), devL2Norm);
    printfIfVerbose("\t\t%18s (L1 Norm): %23.16e\n", "Total error", fldError);
    printf("\t%s%s: %s\n\n", testName.c_str(), parallelString().c_str(),
            testPassedWord(fldError, hstL2Norm, devL2Norm, relErrTol).c_str());
    delete [] devFieldPtr;
    return;
}

template<class T>
inline void compareDeviceVolumeFields
(
    const GeometricField<T, fvPatchField, volMesh>& hstField,
    const deviceGeometricField<T, fvPatchField, volMesh>& devField,
    const bool verbose = false,
    bool testTimeIndex = false,
    const double relErrTol = 1.0 / (1<<29)
)
{
    // Test time index
    if (testTimeIndex)
    {
        printfIfVerbose("\t\tzeptoFOAM time index for %s: %d\n", devField.name().c_str(), devField.timeIndex());
        printfIfVerbose("\t\t OpenFOAM time index for %s: %d\n", hstField.name().c_str(), hstField.timeIndex());
        Info << "\t" << hstField.name() << " timeIndex test: " <<
            testPassedWord(std::fabs(hstField.timeIndex() - devField.timeIndex()),
            hstField.timeIndex(), devField.timeIndex(), relErrTol) << nl << nl;
    }

    // Error estimate (internal field)
    compareDeviceFields
    (
        hstField.primitiveField().cdata(),
        devField.internalField(),
        devField.mesh().nCells(),
        word(devField.name() + " internal field"),
        verbose,
        word(devField.name() + " zeptoFOAM"),
        word(devField.name() + "  OpenFOAM"),
        relErrTol
    );

    // Error estimate (patches)
    for (label patchi = 0; patchi < hstField.boundaryField().size(); ++patchi)
    {
        compareDeviceFields
        (
            hstField.boundaryField()[patchi].cdata(),
            devField.boundaryField()[patchi],
            devField.boundaryField()[patchi].patch().size(),
            word(devField.name() + " patch " + std::to_string(patchi) + " field"),
            verbose,
            word(devField.name() + " zeptoFOAM"),
            word(devField.name() + "  OpenFOAM"),
            relErrTol
        );
    }
    return;
}

template<class T>
inline void compareDeviceSurfaceFields
(
    const GeometricField<T, fvsPatchField, surfaceMesh>& hstField,
    const deviceGeometricField<T, fvsPatchField, surfaceMesh>& devField,
    const bool verbose = false,
    bool testTimeIndex = false,
    const double relErrTol = 1.0 / (1<<29)
)
{
    // Test time index
    if (testTimeIndex)
    {
        printfIfVerbose("\t\tzeptoFOAM time index for %s: %d\n", devField.name().c_str(), devField.timeIndex());
        printfIfVerbose("\t\t OpenFOAM time index for %s: %d\n", hstField.name().c_str(), hstField.timeIndex());
        Info << "\t" << hstField.name() << " timeIndex test: " <<
            testPassedWord(std::fabs(hstField.timeIndex() - devField.timeIndex()),
            hstField.timeIndex(), devField.timeIndex(), relErrTol) << nl << nl;
    }

    // Error estimate (internal field)
    compareDeviceFields
    (
        hstField.primitiveField().cdata(),
        devField.internalField(),
        devField.mesh().nInternalFaces(),
        word(devField.name() + " internal field"),
        verbose,
        word(devField.name() + " zeptoFOAM"),
        word(devField.name() + "  OpenFOAM"),
        relErrTol
    );

    // Error estimate (patches)
    for (label patchi = 0; patchi < hstField.boundaryField().size(); ++patchi)
    {
        compareDeviceFields
        (
            hstField.boundaryField()[patchi].cdata(),
            devField.boundaryField()[patchi],
            devField.boundaryField()[patchi].patch().size(),
            word(devField.name() + " patch " + std::to_string(patchi) + " field"),
            verbose,
            word(devField.name() + " zeptoFOAM"),
            word(devField.name() + "  OpenFOAM"),
            relErrTol
        );
    }
    return;
}

template<class T>
inline void compareFvMatrices
(
    const fvMatrix<T>& hstMatrix,
    const deviceFvMatrix<T>& devMatrix,
    const bool verbose = false,
    const double relErrTol = 1.0 / (1<<29)
)
{

    // Error estimate (diagonal)
    if (hstMatrix.hasDiag() && devMatrix.hasDiag())
    {
        compareDeviceFields<scalar>
        (
            hstMatrix.diag().cdata(),
            devMatrix.diag(),
            hstMatrix.psi().mesh().nCells(),
            word("Matrix diagonal"),
            verbose,
            word("diag zeptoFOAM"),
            word("diag  OpenFOAM"),
            relErrTol
        );
    }

    // Error estimate (upper)
    if (hstMatrix.hasUpper() && devMatrix.hasUpper())
    {
        compareDeviceFields<scalar>
        (
            hstMatrix.upper().cdata(),
            devMatrix.upper(),
            hstMatrix.psi().mesh().nInternalFaces(),
            word("Matrix upper triangular part"),
            verbose,
            word("upper zeptoFOAM"),
            word("upper  OpenFOAM"),
            relErrTol
        );
    }

    // Error estimate (lower)
    if (hstMatrix.hasLower() && devMatrix.hasLower())
    {
        compareDeviceFields<scalar>
        (
            hstMatrix.lower().cdata(),
            devMatrix.lower(),
            hstMatrix.psi().mesh().nInternalFaces(),
            word("Matrix lower triangular part"),
            verbose,
            word("lower zeptoFOAM"),
            word("lower  OpenFOAM"),
            relErrTol
        );
    }

    // Error estimate (internalCoeffs patches)
    for (label patchi = 0; patchi < hstMatrix.internalCoeffs().size(); ++patchi)
    {
        compareDeviceFields<T>
        (
            hstMatrix.internalCoeffs()[patchi].cdata(),
            devMatrix.internalCoeffs()[patchi],
            hstMatrix.internalCoeffs()[patchi].size(),
            word("Matrix internal coefficients for patch " + std::to_string(patchi) + " field"),
            verbose,
            word("ic patch " + std::to_string(patchi) + " zeptoFOAM"),
            word("ic patch " + std::to_string(patchi) + "  OpenFOAM"),
            relErrTol
        );
    }

    // Error estimate (source)
    {
        compareDeviceFields<T>
        (
            hstMatrix.source().cdata(),
            devMatrix.source(),
            hstMatrix.psi().mesh().nCells(),
            word("Linear system source term"),
            verbose,
            word("source zeptoFOAM"),
            word("source  OpenFOAM"),
            relErrTol
        );
    }

    // Error estimate (boundaryCoeffs patches)
    for (label patchi = 0; patchi < hstMatrix.boundaryCoeffs().size(); ++patchi)
    {
        compareDeviceFields<T>
        (
            hstMatrix.boundaryCoeffs()[patchi].cdata(),
            devMatrix.boundaryCoeffs()[patchi],
            devMatrix.boundaryCoeffs()[patchi].size(),
            word("Matrix boundary coefficients for patch " + std::to_string(patchi) + " field"),
            verbose,
            word("bc patch " + std::to_string(patchi) + " zeptoFOAM"),
            word("bc patch " + std::to_string(patchi) + "  OpenFOAM"),
            relErrTol
        );
    }

    return;
}

template <typename Type>
inline scalar cmpScalingFactor
(
    const deviceFvMatrix<Type>& A,
    const scalar cmpt = 0
)
{
    scalar scalingFactor = sumMag(A.source());
    for (label patchi = 0; patchi < A.boundaryCoeffs().size(); ++patchi)
    {
        if (!A.psi().boundaryField()[patchi].coupled())
        {
            scalingFactor += sumMag(A.boundaryCoeffs()[patchi].component(cmpt)());
        }
    }
    return scalingFactor;
}


#endif

// ************************************************************************* //
