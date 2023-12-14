#!/usr/bin/env python3
import numpy as np
import os

os.chdir("/leonardo_scratch/large/userinternal/tzanelli/zeptoFOAM/testCases/cavity2D")
testFiles = list(filter(lambda x : "test" in x, os.listdir(".")))
print(testFiles)
tol = 1e-10

matrixValue = dict()
for test in testFiles:
    matrixValue[test] = []
    with open(test, "r") as f:
        for line in f.readlines():
            if "diagonal" not in line and "lower" not in line and "upper" not in line:
                matrixValue[test].append(float(line.split(" ")[-1]))

n_elements = len(matrixValue[testFiles[0]])
differences = [0.0]*n_elements

for i in range(0, n_elements):
    for key in range(0, len(testFiles)):
        if key == 0:
            differences[i] += matrixValue[testFiles[key]][i]
        else:
            differences[i] -= matrixValue[testFiles[key]][i]
    if differences[i] > tol:
        print(f"{i, differences[i]}: fuori tolleranza")



