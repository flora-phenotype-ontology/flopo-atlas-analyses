#!/bin/bash
#SBATCH --job-name=within-fx
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=300G
#SBATCH --time=06:00:00
#SBATCH --output=/ibex/project/c2014/hohndor/flopo-inat/logs/%x-%A_%a.out
set -euo pipefail
BASE=/ibex/project/c2014/hohndor/flopo-inat
OMP_NUM_THREADS=16 $BASE/env/bin/python -u $BASE/src/fit_within.py $BASE/within/scores $BASE/within/clim $BASE/within/out-fx \
  --block ${SLURM_ARRAY_TASK_ID:-0} --nblocks ${SLURM_ARRAY_TASK_COUNT:-1} --variants T_fx,T_leaf_fx
