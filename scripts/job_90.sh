#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --output=./logs/%x_%j.log
source /etc/profile; module load R/4.4.0
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 ALLOW_WGCNA_THREADS=1; cd .
T=$1; [ "$T" = list ] && T=$(sed -n "${SLURM_ARRAY_TASK_ID}p" data/types.txt)
export CT=$T; export PGENES=2000; export ATASK=$2; Rscript scripts/90_adv.R
