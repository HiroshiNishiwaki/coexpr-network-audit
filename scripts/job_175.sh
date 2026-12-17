#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8
#SBATCH --mem=180G
#SBATCH --time=4:00:00
#SBATCH --output=./logs/%x_%j.log
source /etc/profile
unset R_HOME R_LIBS R_LIBS_USER R_LIBS_SITE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 ALLOW_WGCNA_THREADS=1
cd .
Rscript scripts/175_load_unseen_sc.R
