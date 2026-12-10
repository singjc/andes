#!/bin/bash
# e79_vs_diann.sh: compare.py (andes stable0.5 vs DIA-NN report, all / shared / only precursors) for both e79 arms, seeds 42/1/2.
S=/nfs/research/juan/singj/ionquant-20261130
R=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-30_11_test_dia-ion-quant/runs
PY=/hps/software/users/juan/pride/anaconda3/envs/techsdrf_env/bin/python3
export PYTHONPATH=$S/python-deps-20261203 OPENBLAS_NUM_THREADS=1
cd $S/ta; echo "host $(hostname) compare $(sha256sum compare.py ion_arms.py | cut -c1-12 | tr '\n' ' ')"
for st in di15 m9; do
  if [ $st = m9 ]; then export PB_EXPECTED="HUMAN=0,YEAST=-2.585,ECOLI=-2"; else unset PB_EXPECTED; fi
  for a in ctl span; do for s in 42 1 2; do
    echo "## $st $a s$s"; $PY compare.py $R/pk_s79${a}_$st/fin_s$s/rt/stable0.5.dia_quant.parquet $R/diann_$st/report.parquet 2>&1 | grep -v Warning || echo FAILED
  done; done
done
