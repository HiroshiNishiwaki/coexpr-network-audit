#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=24
#SBATCH --mem=90G
#SBATCH --output=./logs/%x_%j.log
# usage: sbatch job.sh TYPE NB   |  sbatch --array=1-N job.sh list NB
source /etc/profile; module load R/4.4.0
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ALLOW_WGCNA_THREADS=1
cd .; T=$1
if [ "$T" = prep ]; then Rscript scripts/01_prep.R; exit; fi
if [ "$T" = list ]; then T=$(sed -n "${SLURM_ARRAY_TASK_ID}p" data/types.txt); fi
echo "$T $(hostname)"; Rscript scripts/02_run.R $T $2
