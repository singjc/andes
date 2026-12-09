#!/bin/bash
# e76e.sh: evaluate e76 arms mt and mp against the control pk_c36 (70fbf462, prior off): IDs with DIA-NN overlap,
# paired quantification (stable0.5 normalisation), entrapment FDP_c of control and arms, seeds 42/1/2.
set -uo pipefail
S=/nfs/research/juan/singj/ionquant-20261130
R=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-30_11_test_dia-ion-quant/runs
PY=/hps/software/users/juan/pride/anaconda3/envs/techsdrf_env/bin/python3
export PYTHONPATH=$S/python-deps-20261203 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd $S/ta
echo "eval host $(hostname) scripts $(sha256sum id_compare.py paired_quant.py entrap_report.py | cut -c1-12 | tr '\n' ' ')"
rtq() { for b in m9-rt-recovered peak-recovery; do f=$S/$b/pk_c36_$1/fin_s$2/rt/stable0.5.dia_quant.parquet; [ -e $f ] && { echo $f; return; }; done; echo MISSING; }
for st in di15 m9; do
  if [ $st = m9 ]; then export PB_EXPECTED="HUMAN=0,YEAST=-2.585,ECOLI=-2"; else unset PB_EXPECTED; fi
  for s in 42 1 2; do
    echo "## ids $st s$s"
    $PY id_compare.py $R/diann_$st/report.parquet $S/peak-recovery/pk_c36_$st/fin_s$s/$st.dia_quant.parquet \
      $R/pk_mt_$st/fin_s$s/$st.dia_quant.parquet $R/pk_mp_$st/fin_s$s/$st.dia_quant.parquet || echo FAILED
    for a in mt mp; do
      echo "## quant $st s$s c36 vs $a"
      $PY paired_quant.py $(rtq $st $s) $R/pk_${a}_$st/fin_s$s/rt/stable0.5.dia_quant.parquet || echo FAILED
    done
  done
done
for s in 42 1 2; do
  $PY entrap_report.py $S/peak-recovery/ent-v2/pk36/fin_s$s/study.dia_quant.parquet --ratio 1 --cutoff 0.01 --tag _p_target --arm c36 --seed $s \
    || $PY entrap_report.py $R/ent/pk36/fin_s$s/study.dia_quant.parquet --ratio 1 --cutoff 0.01 --tag _p_target --arm c36 --seed $s
done > $S/peak-recovery/ent-v2/actual_report_c36_e76.jsonl
echo "## entrapment"; cat $S/peak-recovery/ent-v2/actual_report_{c36_e76,mt,mp}.jsonl
