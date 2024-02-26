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

#define UNIT_TEST_TOLERANCE 7.105427357601002e-15

#define InfoIfVerbose \
    if (verbose)      \
        Info
#define printfIfVerbose \
    if (verbose)        \
        printf

inline bool checkVerbosity(int& argc, char *argv[])
{
    bool verbose = false;
    for (int ii=0; ii < argc; ii++)
    {
        if (word(argv[ii]) == "-v" || word(argv[ii]) == "-verbose")
        {
            verbose = true;
            for (int jj=(argc - 2) ; jj >= ii; jj--)
            {
                argv[jj] = argv[jj + 1];
            }
            argc--;
        }
    }
    return verbose;
}

inline bool testPassed(scalar difference, scalar value1, scalar value2 = 0, scalar tolerance = UNIT_TEST_TOLERANCE)
{
    scalar value = std::max(std::abs(value1), std::abs(value2)) + tolerance;
    return (std::abs(difference) / value) <= tolerance;
}

inline word testPassedWord(scalar difference, scalar value1, scalar value2 = 0, scalar tolerance = UNIT_TEST_TOLERANCE)
{
    if (testPassed(difference, value1, value2, tolerance))
        return "PASS";
    else
        return "FAIL";
}

// ************************************************************************* //
