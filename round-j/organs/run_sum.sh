#!/bin/bash
cd /mnt/data1/leechuck/paper-j/organs; PY=~/tmp/paper-d/flowering/venv/bin/python
$PY 07_summary.py main strict > log/07.log 2>&1 &
$PY 07_summary.py main wide > log/07_wide.log 2>&1 &
for t in overall coarse monocot nonmonocot; do $PY 07_summary.py $t wide > log/07_$t.log 2>&1 & done
wait
for t in woody herb twoflora; do $PY 07_summary.py $t wide > log/07_$t.log 2>&1 & done
wait
