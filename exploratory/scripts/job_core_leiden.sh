#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=10:00:00
#SBATCH --output=./exploratory/logs/core_leiden.log
./scripts/hd.sh exploratory/scripts/e4_core_leiden.R
