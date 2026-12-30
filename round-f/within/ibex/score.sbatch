#!/bin/bash
#SBATCH --job-name=within-score
#SBATCH --partition=batch
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=10:00:00
#SBATCH --output=/ibex/project/c2014/hohndor/flopo-inat/logs/%x-%A_%a.out
set -euo pipefail
BASE=/ibex/project/c2014/hohndor/flopo-inat
OMP_NUM_THREADS=32 $BASE/env/bin/python -u $BASE/src/score_photos.py $BASE $BASE/heads-final1-bc2 $BASE/within/scores --threads 32 \
  --array-index ${SLURM_ARRAY_TASK_ID:-0} --array-size ${SLURM_ARRAY_TASK_COUNT:-1} ${EXTRA:-}
