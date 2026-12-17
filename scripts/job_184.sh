#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4
#SBATCH --time=6:00:00
#SBATCH --mem=200G
#SBATCH --array=1-5
#SBATCH --output=./logs/pbb_%a.log
A=(x GSE131907 GSE135893 GSE136831 GSE176078 GSE178341)
./scripts/hd.sh scripts/184_pb_build.R ${A[$SLURM_ARRAY_TASK_ID]}
