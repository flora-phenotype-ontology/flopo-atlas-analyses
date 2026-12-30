#!/bin/bash
cd /mnt/data1/leechuck/paper-j/organs; PY=~/tmp/paper-d/flowering/venv/bin/python
( $PY 05_signal.py overall overall > log/05_overall.log 2>&1; $PY 05_signal.py coarse coarse > log/05_coarse.log 2>&1; $PY 05_signal.py monocot subset=monocot > log/05_monocot.log 2>&1 ) &
( $PY 05_signal.py nonmonocot subset=nonmonocot > log/05_nonmonocot.log 2>&1; $PY 05_signal.py woody subset=woody > log/05_woody.log 2>&1; $PY 05_signal.py herb subset=herb > log/05_herb.log 2>&1 ) &
( $PY 05_signal.py twoflora subset=twoflora > log/05_twoflora.log 2>&1; $PY 05_signal.py foc subset=single:eflora-foc > log/05_foc.log 2>&1; $PY 05_signal.py fna subset=single:eflora-fna > log/05_fna.log 2>&1 ) &
( $PY 05_signal.py ftea subset=single:ftea > log/05_ftea.log 2>&1; $PY 05_signal.py naf subset=single:nybg-naf > log/05_naf.log 2>&1; $PY 05_signal.py fdac subset=single:fdac > log/05_fdac.log 2>&1; $PY 05_signal.py wfo subset=wfo > log/05_wfo.log 2>&1 ) &
wait
