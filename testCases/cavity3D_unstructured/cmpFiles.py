#!/usr/bin/env python3
import sys
import math

argc = len(sys.argv)
if argc < 4:
    print("ERROR: Not enough input arguments!")
    exit()
file1 = sys.argv[1]
file2 = sys.argv[2]
numLines = int(sys.argv[3])

error = 0.0
file1Id = open(file1, 'r')
file2Id = open(file2, 'r')

for ii in range(numLines):
    v1 = float(file1Id.readline())
    v2 = float(file2Id.readline())
    error += abs(v1 - v2)

print(error)

file2Id.close()
file1Id.close()


