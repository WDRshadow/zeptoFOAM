#!/bin/bash
cd testCases/cavity3D
if [[ ! -d constant/polyMesh ]]; then :
    blockMesh
fi
deviceLaplacianFoam
cd ../..
