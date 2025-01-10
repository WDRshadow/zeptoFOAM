**[Requirements](#requirements)** | **[Compilation procedure](#compilation-procedure)** | **[Executing Unit Tests](#executing-unit tests)**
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

    ./Allwmake -cu <compute capability>

If unspecified, the compute capability of the target hardware is assumed
to be 80.
You can specify which solvers to build with the -s flag (default: all)

    ./Allwmake -s <solvers>

You can also specify which unit tests to build with the -ut flag (default: none)

    ./Allwmake -ut <unit tests>

Available solvers and unit tests can be found in the ./wmake/solverList and
./wmake/unitTestList files respectively.
To compile the AmgX coupling interface and to link to the AmgX package please run

    ./Allwmake -am

This requires the **AMGX_INC** environment variable pointing to the AmgX include
folder and the **AMGX_LIB** environment variable pointing to its build folder.
Finally, to compute the Umpire coupling interface and to link to the Umpire package please run

    ./Allwmake -um

This requires the **UMPIRE_INC** environment variable pointing to the Umpire include
folder and the **UMPIRE_LIB** environment variable pointing to its build folder.

## Executing Unit Tests

zeptoFOAM contains a list of unit tests for regression testing.
In order to run all the unit tests digit the following command

    ./runUnitTests.sh -n <nCores>

A list of unit tests to run can be specified with the -ut flag

    ./runUnitTests.sh -ut <unit tests>

Unit tests can be run on any of the test cases in the ./testCases
folder. To specify a list of test cases, use the -tc flag

    ./runUnitTests.sh -tc <test cases>

Unit tests can be run with the -am flag to compare the results of
AmgX with those of OpenFOAM's GAMG precinditioner

    ./runUnitTests.sh -am

This requires the AmgX coupling interface to be compiled, see above.
