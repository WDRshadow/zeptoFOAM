#!/usr/bin/env python3
import numpy as np
import random
import matplotlib.pyplot as plt

random.seed()

def randFloat():
    return float(random.randint(-2**63,2**63-1))/(2.0**64)+0.5

def randFloats(shape):
    array=np.zeros(np.prod(shape))
    for ii in range(len(array)):
        array[ii] = randFloat()
    array=np.reshape(array,shape)
    return array


N = 8192

alpha = randFloats(N)
theta = 2.0 * np.pi * (randFloats(N) - 0.5)
gamma = 2.0 * np.pi * (randFloats(N) - 0.5)

v1 = np.ones((N, 3))
v1[:,0]*=np.exp(1)
v1[:,1]*=np.pi
v1[:,2]*=(np.sqrt(5)*0.5+0.5)
v2 = np.zeros((N, 3))
v3 = np.zeros((N, 3))

v2[:,0] = np.cos(theta)*np.sin(gamma)
v2[:,1] = np.sin(theta)*np.sin(gamma)
v2[:,2] = np.cos(gamma)

for jj in range(3):
    v3[:,jj] = (v1[:,jj] - alpha * v2[:,jj]) / (np.ones(N) - alpha)

print(np.sum(abs(np.transpose(np.tile(alpha,(3,1)))*v2+(1-np.transpose(np.tile(alpha,(3,1))))*v3-v1))/N)

fileName="./prova"

fileId = open(fileName,'w')

fileId.writelines("FoamFile\n")
fileId.writelines("{\n")
fileId.writelines("    version     2.0;\n")
fileId.writelines("    format      ascii;\n")
fileId.writelines("    class       dictionary;\n")
fileId.writelines("    object      prova;\n")
fileId.writelines("}\n")
fileId.writelines("\n")

out = "N " + str(N) + ";\n"
fileId.writelines(out)

fileId.writelines("alpha nonuniform List<scalar>\n")
out = str(N) + "\n"
fileId.writelines(out)
fileId.writelines("(\n")
for ii in range(N):
    out = "    " + str(alpha[ii]) + "\n"
    fileId.writelines(out)
fileId.writelines(");\n")
fileId.writelines("\n")

fileId.writelines("v1 nonuniform List<vector>\n")
out = str(N) + "\n"
fileId.writelines(out)
fileId.writelines("(\n")
for ii in range(N):
    out = "    (" + str(v1[ii,0]) + " " + str(v1[ii,1]) + " " + str(v1[ii,2]) + ")\n"
    fileId.writelines(out)
fileId.writelines(");\n")
fileId.writelines("\n")

fileId.writelines("v2 nonuniform List<vector>\n")
out = str(N) + "\n"
fileId.writelines(out)
fileId.writelines("(\n")
for ii in range(N):
    out = "    (" + str(v2[ii,0]) + " " + str(v2[ii,1]) + " " + str(v2[ii,2]) + ")\n"
    fileId.writelines(out)
fileId.writelines(");\n")
fileId.writelines("\n")

fileId.writelines("v3 nonuniform List<vector>\n")
out = str(N) + "\n"
fileId.writelines(out)
fileId.writelines("(\n")
for ii in range(N):
    out = "    (" + str(v3[ii,0]) + " " + str(v3[ii,1]) + " " + str(v3[ii,2]) + ")\n"
    fileId.writelines(out)
fileId.writelines(");\n")
fileId.writelines("\n")

fileId.close()

