#!/bin/bash
#SBATCH --job-name=within-agg
#SBATCH --partition=batch
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/ibex/project/c2014/hohndor/flopo-inat/logs/%x-%j.out
B=/ibex/project/c2014/hohndor/flopo-inat
$B/env/bin/python -u $B/src/agg_sizes.py $B/within/scores $B/within/sizes_spcell.npz
