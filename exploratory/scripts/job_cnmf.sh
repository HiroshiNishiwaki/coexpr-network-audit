#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=12:00:00
#SBATCH --array=1-59
#SBATCH --output=./exploratory/logs/cnmf_%a.log
cd .; unset PYTHONPATH; export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=$TMPDIR
D=$(ls -d ./scratch/sc_ext/hs/* | sed -n ${SLURM_ARRAY_TASK_ID}p)
python exploratory/scripts/e2_cnmf.py $D
