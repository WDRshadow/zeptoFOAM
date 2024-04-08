#!/bin/bash
#load required modules and define environment variables
#
pub="/leonardo/pub/userinternal/ggiaquin"
module purge
module load profile/base
module load nvhpc/23.11
module load cuda/12.1
module load zlib/1.2.13--gcc--11.3.0
module load boost/1.80.0--openmpi--4.1.4--nvhpc--23.1
module load openmpi/4.1.4--nvhpc--23.1-cuda-11.8
module use $pub/modules
module load umpire
export NVHPC_CUDA_HOME=${CUDA_HOME}

# define project directory
if [ ! $PROJECT_DIR ]; then
    PROJECT_DIR="${BASH_SOURCE:-${ZSH_NAME:+$0}}";
    [ -n "$PROJECT_DIR" ] && PROJECT_DIR="$(\cd $(dirname $PROJECT_DIR)/.. && \pwd -L)"
    export PROJECT_DIR
    echo "PROJECT_DIR = $PROJECT_DIR"
fi

#check if openfoam is lodaded
if [ ! $WM_PROJECT_DIR ]; then
    echo "ERROR: load OpenFOAM env first"
fi

