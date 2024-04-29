**[Requirements](#requirements)** | **[Compilation](#Compilation)** |
# zeptoFOAM

zeptoFOAM is an OpenFOAM plugin in which all the internal data structures, coding style and naming conventions are taken (as much as possible) from openFOAM. 
It is an external library containing a refactoring of two OpenFOAM core libraries, i.e. OpenFOAM and finiteVolume, implementing the following features:

- same **Domain specific language (DSL)**
- **explicit** memory management via a memory pool manager
- **separation** of data structure and algorithms acting on it
- **flexibility** towards hardware technology (both GPU and CPU)
- based on **domain decomposition** and communication among subdomains with MPI
- rely on **third-party libraries** (e.g. AmgX) for linear algebra solvers.


## Requirements

zeptoFOAM has the following requirements

*  _OpenFOAM_ > 2306
*  _gcc_ or _nvc++_ 

For NVIDIA GPU support
* _nvcc_
* _cuda_

For AmgX support
* _nvcc_
* _cuda_
* _AmgX_

For Umpire Support
* _Umpire_

### Documentation build

To be added

## Compilation procedure

zeptoFOAM uses wmake to build. From the source directory you can run

    ./Allwmake -j <nCores>

Additionally, we provide several command line flags to customize the build.
To build the CUDA gpu version please run the following command

    ./Allwmake -cu
    
To compile the AmgX coupling interface and to link to the AmgX package please run

    ./Allwmake -am
    
Finally, to compute the Umpire coupling interface and to link to the Umpire package please run    

     ./Allwmake -um

## Executing Unit Tests

zeptoFOAM contains a list of unit tests for regression testing.
In order to run all the unit tests digit the following command

    ./runUnitTests.sh

