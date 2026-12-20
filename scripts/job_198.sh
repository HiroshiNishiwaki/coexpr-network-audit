#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --job-name=scfc
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=6
#SBATCH --mem=96G
#SBATCH --time=6:00:00
#SBATCH --array=4-11,14-21
#SBATCH --output=./logs/198_%a.log
# rerun of 198 after the OnDemand session ran out of memory (2026-12-17); k=1,2,3,12,13 already done
./scripts/hd.sh scripts/198_sc_final_cells.R $SLURM_ARRAY_TASK_ID
