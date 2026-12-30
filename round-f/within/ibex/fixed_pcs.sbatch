#!/bin/bash
#SBATCH --job-name=within-pcs
#SBATCH --partition=batch
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/ibex/project/c2014/hohndor/flopo-inat/logs/%x-%j.out
set -euo pipefail
BASE=/ibex/project/c2014/hohndor/flopo-inat
OMP_NUM_THREADS=8 $BASE/env/bin/python -u $BASE/src/fixed_pcs.py $BASE/within/scores $BASE/within/fixed_pcs.npy
