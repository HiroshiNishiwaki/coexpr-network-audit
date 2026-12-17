#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=13
#SBATCH --mem=150G
#SBATCH --time=3:00:00
#SBATCH --output=./logs/%x_%j.log
source /etc/profile; module load R/4.4.0
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 ALLOW_WGCNA_THREADS=1; cd .

Rscript scripts/151_denoise_merge.R
