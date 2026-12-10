#!/bin/bash
# span_stages.sh: span_stages.py on DI15, p36 (36 cycles, prior) against pq (inferred span, prior), seed 42.
S=/nfs/research/juan/singj/ionquant-20261130
R=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-30_11_test_dia-ion-quant/runs
PY=/hps/software/users/juan/pride/anaconda3/envs/techsdrf_env/bin/python3
export PYTHONPATH=$S/python-deps-20261203 OPENBLAS_NUM_THREADS=1
cd $S/ta
echo "host $(hostname) span_stages $(sha256sum span_stages.py | cut -c1-12)"
$PY span_stages.py $S/peak-recovery/pk_p36_di15 $R/pk_pq_di15 di15 42
