#!/bin/bash

# Help message
printHelp()
{
  echo " "
  echo " Usage: ./runTest2D.sh [option]"
  echo ""
  echo "options:"
  echo "  -h  | -help              : show help"
  echo "  -nu | -nonUniform        : run non-uniform mesh test"
  echo "  -us | -unstructured      : run unstructured mesh test"
  echo "  -cs | -compute-sanitizer : run with compute-sanitizer"
  echo ""
};

testCaseFolder="testCases/cavity2D"
preProcess="blockMesh"
executable="deviceLaplacianFoam"

# Parse arguments and options
while [ "$#" -gt 0 ]
do
    case "$1" in
        ('') ;;
        (- | --) shift; break ;;  # Stop option parsing

        -h | -help*)
            printHelp
            exit
            ;;

        -nu | -nonUniform*)
			testCaseFolder="${testCaseFolder}_nonUniform"
            ;;

        -us | -unstructured*)
			testCaseFolder="${testCaseFolder}_unstructured"
			preProcess=""
            ;;

        -cs | -compute-sanitizer*)
            executable="compute-sanitizer ${executable}"
            ;;

        *)
            break
            ;;

    esac
    shift
done

cd ${testCaseFolder}
if [[ ! -d constant/polyMesh ]]; then :
        ${preProcess}
fi
${executable}
cd ../..

