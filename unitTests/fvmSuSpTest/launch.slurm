#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --mem=494000
#SBATCH --gres=gpu:4
#SBATCH --exclusive
#SBATCH --time=00:29:59
#SBATCH --job-name=ZFGrdTst
#SBATCH --output=zeptoFOAMGradientTest.out
#SBATCH --error=zeptoFOAMGradientTest.out
#SBATCH --partition=boost_usr_prod
#SBATCH --account=cin_staff

echo "Attempting to delete /tmp/nvidia..."
rm -rf /tmp/nvidia
echo "Creating local link to temporary directory..."
ln -s $TMPDIR /tmp/nvidia
echo "Launchig profiling of application..."
nsys profile -o zeptoFoamGradientTest --trace=cuda,nvtx --force-overwrite=true --stats=true ./fvmSuSpTest
echo "Attempting to delete /tmp/nvidia..."
rm -rf /tmp/nvidia 2> /dev/null
echo "Deleting local link..."
rm -rf nvidia
echo "Done."

