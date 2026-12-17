#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4
#SBATCH --time=6:00:00
#SBATCH --mem=48G
#SBATCH --array=1-21
#SBATCH --output=./logs/hs_%a.log
cd .
scripts/hd.sh scripts/185_hs_export.R $SLURM_ARRAY_TASK_ID
unset PYTHONPATH; export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=$TMPDIR
python scripts/186_hotspot.py $(grep "^export" logs/hs_$SLURM_ARRAY_TASK_ID.log | awk '{print "./scratch/sc_ext/hs/"$2}')
