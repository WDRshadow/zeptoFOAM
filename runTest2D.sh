#!/bin/bash
cd testCases/cavity2D
if [[ ! -d constant/polyMesh ]]; then :
	blockMesh
fi
deviceLaplacianFoam
cd ../..
