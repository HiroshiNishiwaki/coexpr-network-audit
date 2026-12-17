#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=27
#SBATCH --mem=180G
#SBATCH --time=4:00:00
#SBATCH --output=./logs/%x_%j.log
./scripts/hd.sh scripts/166_truth_main.R
