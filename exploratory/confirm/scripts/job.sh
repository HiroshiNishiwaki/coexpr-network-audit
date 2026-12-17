#!/bin/bash
#SBATCH --account=PAS1695
#SBATCH --partition=nextgen
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=6:00:00
#SBATCH --output=/users/PAS1695/nishiwaki/rmt/exploratory/confirm/logs/c_%a.log
cd /users/PAS1695/nishiwaki/rmt; K=$(printf %02d $SLURM_ARRAY_TASK_ID); Y=/fs/scratch/PAS1695/nishiwaki/envs/hotspot/bin/python
(unset PYTHONPATH; PYTHONNOUSERSITE=1 $Y exploratory/confirm/scripts/c1_load.py $SLURM_ARRAY_TASK_ID) && scripts/hd.sh exploratory/confirm/scripts/c2_base.R $SLURM_ARRAY_TASK_ID && (unset PYTHONPATH; PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=$TMPDIR $Y exploratory/confirm/scripts/c3_hotspot.py "/fs/scratch/PAS1695/nishiwaki/sc_confirm/hs/C${K}_*")
