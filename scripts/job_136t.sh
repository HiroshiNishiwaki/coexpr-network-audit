#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32
#SBATCH --mem=180G
#SBATCH --time=8:00:00
#SBATCH --output=./logs/%x_%j.log
source /etc/profile; module load R/4.4.0
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 ALLOW_WGCNA_THREADS=1; cd .

export CO_ONLY="GSE41613,HNSC,GSE205672"
Rscript scripts/136_multiverse51.R
