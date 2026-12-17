#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=10:00:00
#SBATCH --output=./exploratory/logs/score.log
./scripts/hd.sh exploratory/scripts/e3_score.R
