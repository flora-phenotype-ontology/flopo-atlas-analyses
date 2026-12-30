#!/bin/bash
#SBATCH --job-name=climlink2
#SBATCH --partition=cpu-only
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:30:00
#SBATCH --output=/mnt/data/u/hohndor/flopo-climlink/logs/%x-%j.out
B=/mnt/data/u/hohndor/flopo-climlink; cd $B; export TMPDIR=$B/tmp OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16
$B/venv/bin/python -u src/s2_climate.py data out 2>&1 | cut -c1-400
