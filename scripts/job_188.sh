#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=20
#SBATCH --mem=180G
#SBATCH --time=10:00:00
#SBATCH --output=./logs/ablation.log
./scripts/hd.sh scripts/188_ablation.R
