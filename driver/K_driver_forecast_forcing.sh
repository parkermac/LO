#!/bin/bash

## Nodes
#SBATCH --nodes=1

## Tasks per node
#SBATCH --ntasks-per-node=3

## Walltime 
#SBATCH --time=01:00:00

## Set memory use. Each slice (32 cores) has 256G
#SBATCH --mem=128G

# Do not return until the job is finished
#SBATCH --wait

#SBATCH --cpus-per-task=10

CURRENT_USER=$(whoami)

source /gscratch/macc/$CURRENT_USER/miniconda3/etc/profile.d/conda.sh

conda activate loenv

# These exports, along with the cpus-per-task set above
# (and workers=10 in the nearest neighbor code, e.g. in tracker2)
# allow fast multi-threading in python.

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK      # For OpenMP
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK # For OpenBLAS
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK      # For Intel MKL
export VECLIB_MAXIMUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK

# These lines were used in testing to see if the conda environment loaded correctly.
# echo -e "Pre: $(date)\n" > /gscratch/macc/parker/LO/driver/sbatch_test.txt
# conda list >> /gscratch/macc/parker/LO/driver/sbatch_test.txt

LOd=/gscratch/macc/$CURRENT_USER/LO/driver

#python3 $LOd/driver_forcing00.py -g cas7 -r forecast -f tide01 -k True -kuser pmacc > $LOd/tide01_cas7.log

#python3 $LOd/driver_forcing00.py -g cas7 -r forecast -f atm02 -k True -kuser pmacc > $LOd/atm02_cas7.log

#python3 $LOd/driver_forcing00.py -g cas7 -r forecast -f ocnG01 -do_bio True -k True -kuser pmacc > $LOd/ocnG01_cas7.log

python3 $LOd/driver_forcing00.py -g cas7 -r forecast -tP trapsP01 -f trapsN00 -k True -kuser pmacc > $LOd/trapsN00_cas7.log
