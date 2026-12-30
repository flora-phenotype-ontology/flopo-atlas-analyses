#!/bin/sh
# rerun of the pair analyses after intervals were put on one branch per pair (lib.unwrap), 20 Dec 2026
cd /mnt/data1/leechuck/paper-e/insects; export TMPDIR=$PWD/tmp OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 NPIT=150 NPB=20; PY=$HOME/tmp/paper-d/flowering/venv/bin/python
for t in lep bee_obs bee_all bee_spec; do ( $PY e_main.py $t > e_main_$t.log 2>&1; echo "e_main $t $?" ) & done; wait
for t in lep bee_obs; do ( $PY j_own.py $t > j_own_$t.log 2>&1; $PY g_species.py $t > g_species_$t.log 2>&1; echo "post $t $?" ) & done
( $PY m_transect.py > m_transect.log 2>&1; echo "transect $?" ) &
( $PY h_huang_fit.py > h_huang_fit.log 2>&1; echo "huang $?" ) &
$PY m_spec.py > m_spec.log 2>&1; echo "spec $?"
wait
$PY m_table.py > m_table.log 2>&1; echo "table $?"; $PY m_fig.py > m_fig.log 2>&1; echo "fig $?"; $PY k_synth.py > k_synth.log 2>&1; echo "synth $?"
echo CHAIN DONE
