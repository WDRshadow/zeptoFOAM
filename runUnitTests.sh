#!/bin/bash
#/*---------------------------------------------------------------------------*\
#-------------------------------------------------------------------------------
#    Copyright (C) 2023-2024 CINECA
#-------------------------------------------------------------------------------
#License
#    This file is part of zeptoFOAM.
#
#    zeptoFOAM is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#
#    zeptoFOAM is distributed in the hope that it will be useful, but
#    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
#    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
#    for more details.
#
#    You should have received a copy of the GNU General Public License
#    along with zeptoFOAM.
#    If not, see <http://www.gnu.org/licenses/>.
#
#Script
#    runUnitTests.sh
#
#Description
#    Bash script to automate running zeptoFOAM's unit tests
#
#\*---------------------------------------------------------------------------*/

# Help message
printHelp()
{
    echo " "
    echo " Usage: ./runUnitTests.sh [option]"
    echo ""
    echo "options:"
    echo "  -h       | -help           : Show help"
    echo "  -cu      | -cuda           : Specify whether cuda is enabled"
    echo "                               (this is useful for parallel runs)"
    echo "  -n N     | -np N           : Run in parallel over N processes"
    echo "  -ut LIST | -unittests LIST : Specify which unit tests to run"
    echo "  -tc LIST | -testcases LIST : Specify which test cases to run the"
    echo "                               unit tests on"
    echo "  -am      | -amgx           : Compare AmgX and GAMG results for"
    echo "                               solver tests (requires CUDA)"
    echo ""
};

# Delete all subfolders of a parallel run
clearParallelRun()
{
    if [[ -d "processor0" ]]; then :
        rm -rf processor*
    fi
}

# Link test case and run blockMesh if missing
linkTestCase()
{
    testCase="$1"
    tempFileName="$2"
    testCaseDir="../../testCases/${testCase}"
    if [[ ! -d "${testCaseDir}/constant/polyMesh" ]]; then :
        blockMesh -case "${testCaseDir}" > "${tempFileName}"
    fi
    ./createLinks "${testCase}"
}

# Launch selected unit test, in parallel if requested
launchUnitTest()
{
    unitTest="$1"
    tempFileName="$2"
    numProcesses="$3"
    have_cuda="$4"
    have_amgx="$5"

    if [[ ${numProcesses} -gt 1 ]]; then :

        # Check for a previous parallel run with a different number of processes
        if [[ -d "processor${numProcesses}" ]] || [[ ! -d "processor$((numProcesses-1))" ]]; then :
            clearParallelRun
        fi

        # Decompose the case if not done already
        if [[ ! -d "processor0" ]] || [[ ! -d "processor$((numProcesses-1))" ]]; then :
            decomposePar -decomposeParDict "system/decomposeParDict.${numProcesses}" > ${tempFileName}
        fi

        #if [[ "${have_cuda}" == "true" ]]; then :
            # Build parallel execution command for cuda version
            # WARNING: This currently works only for a single node
            #gpu=0
            #launchCommand=""
            #while [[ ${gpu} -lt ${numProcesses} ]]; do :
            #    launchCommand="${launchCommand}-np 1 -x CUDA_VISIBLE_DEVICES=${gpu} ./${unitTest} -parallel"
            #    if [[ ! ${gpu} == $((numProcesses-1)) ]]; then :
            #        launchCommand="${launchCommand} : "
            #    fi
            #    gpu=$((gpu+1))
            #done
        #else
            # Simple parallel execution command (CPU version)
            launchCommand="-np ${numProcesses} ./${unitTest} -parallel"
        #fi

        if [[ "${have_amgx}" == "true" ]]; then :
            launchCommand="${launchCommand} -amgx"
        fi

        launchCommand="mpirun ${launchCommand}"

        # Parallel run
        ${launchCommand} > ${tempFileName} 2> ${tempFileName}_err

    else

        # Serial run
        ./${unitTest} > ${tempFileName} 2> ${tempFileName}_err

    fi
}

#------------------------------------------------------------------------------
# Initialize variables

# Unit tests to run
unitTestFullList="$(cat wmake/unitTestList)"
unitTestList=(  "gradient"     \
                "laplacianFoamTest" \
                "icoFoamTest" \
                "pisoFoamTest" )
#               "geoFieldCopy" \
#               "geoMeshFld"   \

# Test cases to be used
testCaseFullList="$(ls testCases)"
testCaseList=(  "cavity2D" \
                "cavity3D" \
                "cavity3D_unstructured" )

numProcesses=1

#------------------------------------------------------------------------------
# Parse arguments and options
while [ "$#" -gt 0 ]
do
    case "$1" in
        ('') ;;
        (- | --) shift; break ;;  # Stop option parsing

        # Show help
        -h | -help*)
            printHelp
            exit
            ;;

        # Compile cuda version
        -cu | -cuda*)
            export have_cuda=true
            ;;

        # Parallel run on a specified number of cores
        -n | -np*)
            case "$2" in
            [0-9]*)
                numProcesses=$2
                shift
                ;;
            esac
            ;;

         # Specify which unit tests to run
        -ut | -unittests*)
            iterate=true
            ii=0
            unitTestList=()
            while ${iterate}; do :
                iterate=false
                for unitTest in ${unitTestFullList}; do :
                    if [ "$2" == "$(basename ${unitTest})" ]; then :
                        unitTestList[${ii}]="$(basename ${unitTest})"
                        ii=$((ii+1))
                        shift
                        iterate=true
                        break
                    fi
                done
            done
            ;;

         # Specify which test cases to run
        -tc | -testcases*)
            iterate=true
            jj=0
            testCaseList=()
            while ${iterate}; do :
                iterate=false
                for testCase in ${testCaseFullList}; do :
                    if [ "$2" == "$(basename ${testCase})" ]; then :
                        testCaseList[${jj}]="$(basename ${testCase})"
                        jj=$((jj+1))
                        shift
                        iterate=true
                        break
                    fi
                done
            done
            ;;

        # Specify whether to use AmgX
        -am | -amgx*)
            export have_amgx=true
            ;;

        # Default
        *)
            break
            ;;

    esac
    shift
done

parallelMessage=""
if [[ ${numProcesses} -gt 1 ]]; then :
    parallelMessage=" over ${numProcesses} processes"
fi

#------------------------------------------------------------------------------
# Run unit tests
passed=0
failed=0
errors="false"
if [[ -d ${TMPDIR} ]]; then :
    TMPDIR_LOCAL="${TMPDIR}"
else
    TMPDIR_LOCAL="."
fi

time1="$(date +%s)"
for unitTest in "${unitTestList[@]}"; do :
    cd "unitTests/${unitTest}"

    for testCase in "${testCaseList[@]}"; do :

        tempFileName="${TMPDIR_LOCAL}/temp_$(date +%N)"

        linkTestCase ${testCase} ${tempFileName}

        echo ""
        echo "Running ${unitTest} unit test with ${testCase} setup${parallelMessage}:"

        launchUnitTest ${unitTest} ${tempFileName} ${numProcesses} ${have_cuda} ${have_amgx}

        grep -E "(PASS|FAIL)" ${tempFileName}
        passed=$((passed+$(grep "PASS" ${tempFileName} | wc -l)))
        failed=$((failed+$(grep "FAIL" ${tempFileName} | wc -l)))
        if [[ ! -z $(cat ${tempFileName}_err) ]]; then :
            errors="true"
            cat ${tempFileName}_err
        fi
        rm -rf ${tempFileName} ${tempFileName}_err

    done
    cd ../..

done
time2="$(date +%s)"

#------------------------------------------------------------------------------
# Output results
echo ""
echo "Time elapsed: $((time2-time1)) [s]"
echo ""
echo "Tests run    :  $((passed+failed))"
echo "Tests passed :  ${passed}"
echo "Tests failed :  ${failed}"
echo ""
if [[ "${errors}" == "true" ]]; then :
    echo "Some unit tests returned errors"
echo ""
fi

#------------------------------------------------------------------------------
