#!/bin/bash
# run.sh DIR TAG CMD...   one analysis step, logged; exit code appended to log/status.tsv
W=/mnt/data2/leechuck/paper-g; D=$1; T=$2; shift 2; cd $W/$D
export TMPDIR=$PWD/tmp MPLCONFIGDIR=$PWD/tmp PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 ARROW_IO_THREADS=2
export PY=$HOME/tmp/paper-d/flowering/venv/bin/python; s=$(date +%s)
bash -c "$*" > $W/log/$T.log 2>&1; echo -e "$T\t$?\t$(( $(date +%s)-s ))s" >> $W/log/status.tsv
