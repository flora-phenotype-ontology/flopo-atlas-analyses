#!/bin/bash
#SBATCH --job-name=climlink
#SBATCH --partition=cpu-only
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=02:30:00
#SBATCH --output=/mnt/data/u/hohndor/flopo-climlink/logs/%x-%j.out
set -uo pipefail
B=/mnt/data/u/hohndor/flopo-climlink; cd $B; export TMPDIR=$B/tmp; mkdir -p $TMPDIR out logs
if [ ! -x $B/venv/bin/python ]; then
  /mnt/data/u/hohndor/flopo-vision/vision-pixi/envs/default/bin/python -m venv $B/venv && $B/venv/bin/pip install -q --no-cache-dir numpy pandas pyarrow scipy scikit-learn || exit 3
fi
PY=$B/venv/bin/python; export OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3
$PY -c "import pandas, sklearn, pyarrow; print(pandas.__version__, sklearn.__version__)"
for v in photo_onset photo_onset_family photo_onset_NAm photo_onset_Eur photo_end photo_median photo_winter photo_rain_dry sheet_day sheet_day_family; do
  $PY -u src/s1_scan.py data out $v > logs/s1_$v.log 2>&1 &
done
wait
for s in 1 2 3 4 5 6 7 8 9 10; do PSEED=$s $PY -u src/s1_scan.py data out photo_placebo > logs/s1_placebo_$s.log 2>&1 & done
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 $PY -u src/s2_climate.py data out > logs/s2.log 2>&1
wait
tail -n 3 logs/s1_*.log; tail -n 40 logs/s2.log; ls -la out
