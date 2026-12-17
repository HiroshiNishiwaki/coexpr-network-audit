#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=25
#SBATCH --mem=150G
#SBATCH --time=4:00:00
#SBATCH --output=./logs/%x_%j.log
./scripts/hd.sh scripts/172_dev.R test single,leiden
