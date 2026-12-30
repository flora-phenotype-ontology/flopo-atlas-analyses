#!/bin/bash
#SBATCH --job-name=shrinkF-s1
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/ibex/project/c2014/hohndor/flopo-herb/shrink-f/logs/%x-%j.out
set -euo pipefail
O=/ibex/project/c2014/hohndor/flopo-herb/shrink-f
export TMPDIR=$O/tmp OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK; mkdir -p $TMPDIR
/ibex/project/c2014/hohndor/flopo-inat/env/bin/python -u $O/s1_predict.py $O
