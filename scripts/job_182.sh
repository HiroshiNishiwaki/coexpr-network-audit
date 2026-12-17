#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4
#SBATCH --mem=80G
#SBATCH --time=10:00:00
#SBATCH --array=1-21
#SBATCH --output=./logs/scfin_%a.log
./scripts/hd.sh scripts/182_sc_final.R $SLURM_ARRAY_TASK_ID
