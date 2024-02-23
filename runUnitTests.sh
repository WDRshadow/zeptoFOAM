#!/bin/bash

# Unit tests to run
unitTestList=(  "gradient"     \
                "geoFieldCopy" \
                "geoMeshFld"   \
                "laplacianFoamTest" \
                "icoFoamTest" )

# Test cases to be used
testCaseList=(  "cavity2D" \
                "cavity3D" \
                "cavity3D_unstructured" )

passed=0
failed=0
if [[ ! -d ${TMPDIR} ]]; then :
    export TMPDIR="."
fi
time1="$(date +%s)"
for unitTest in "${unitTestList[@]}"; do :
    cd unitTests/${unitTest}
    for testCase in "${testCaseList[@]}"; do :
        tempFileName="${TMPDIR}/temp_$(date +%N)"
        ./createLinks ${testCase}
        echo ""
        echo "Running ${unitTest} unit test with ${testCase} setup:"
        ./${unitTest} > ${tempFileName}
        grep -E "(PASS|FAIL)" ${tempFileName}
        passed=$((passed+$(grep "PASS" ${tempFileName} | wc -l)))
        failed=$((failed+$(grep "FAIL" ${tempFileName} | wc -l)))
        rm -rf ${tempFileName}
    done
    cd ../..
done
time2="$(date +%s)"

echo ""
echo "Time elapsed: $((time2-time1)) [s]"
echo ""
echo "Tests run    :  $((passed+failed))"
echo "Tests passed :  ${passed}"
echo "Tests failed :  ${failed}"
echo ""
