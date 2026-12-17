#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=10
#SBATCH --mem=80G
#SBATCH --time=10:00:00
#SBATCH --output=./logs/variance.log
./scripts/hd.sh scripts/189_variance.R
