#!/bin/bash
# span_moves.sh: span_moves.py on DI15 (and M9) for the 36-cycle RT-prior arm p36 against the
# inferred-span arm pq (both 70fbf462-based, prior on), seeds 42/1/2.
S=/nfs/research/juan/singj/ionquant-20261130
R=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-30_11_test_dia-ion-quant/runs
PY=/hps/software/users/juan/pride/anaconda3/envs/techsdrf_env/bin/python3
export PYTHONPATH=$S/python-deps-20261203 OPENBLAS_NUM_THREADS=1
cd $S/ta
echo "host $(hostname) span_moves $(sha256sum span_moves.py | cut -c1-12)"
for s in 42 1 2; do $PY span_moves.py $S/peak-recovery/pk_p36_di15 $R/pk_pq_di15 di15 $s || echo FAILED; done
