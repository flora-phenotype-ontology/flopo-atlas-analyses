#!/bin/bash
# run one script with small thread pools; retry while the shared machine refuses memory (strict overcommit)
cd /mnt/data1/leechuck/paper-f/tropics; export TMPDIR=$PWD/tmp OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 ARROW_IO_THREADS=2 MALLOC_ARENA_MAX=2
log=$1; shift
for i in 1 2 3 4 5 6 7 8; do
  ~/tmp/paper-d/flowering/venv/bin/python "$@" > "$log" 2>&1 && exit 0
  grep -q -E "MemoryError|failed to map|Cannot allocate" "$log" || exit 1
  sleep 60
done
