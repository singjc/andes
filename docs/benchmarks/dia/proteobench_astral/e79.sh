#!/bin/bash
# e79.sh <arm> <stage>: exp/dia-span2 data-driven traced span (ANDES_EXP_SPAN_Q) on main b8e0c3a6.
#   arm ctl: the same binary with the span at main's 36 cycles.
#   arm span: ANDES_EXP_SPAN_Q=0.99, each run traced within the 99th percentile of its RT-ridge members' absolute
#   calibrated RT residual (at least 36 and at most 72 cycles); the joint model keeps 36 cycles in both arms.
#   Both run the full study path: search, transfer (quant extract), finalize, with one binary, so the Dec 3 inferred-span
#   arm's (pq) DI15 E. coli regression can be told apart from a finalize-version difference against its control.
#   build | search (1-12: study x run) | extract (1-12) | finalize (1-6: study x seed 42,1,2) | rt (1-6)
#   ent_search (1-3) | ent_extract (1-3) | ent_finalize (1-3: seed 42,1,2) | ent_eval | eval (arm ignored)
set -uo pipefail
ARM=$1; STAGE=$2
ROOT=/hps/nobackup/juan/pride/reanalysis
W=$ROOT/quantms-work/andes
XR=$W/2026-11-12_02_run_experiment-runner
R=$W/2026-11-30_11_test_dia-ion-quant/runs
S=/nfs/research/juan/singj/ionquant-20261130
DS=$ROOT/quantms-test-datasets/benchmarks/dia/OrbitrapAstral
PY=/hps/software/users/juan/pride/anaconda3/envs/techsdrf_env/bin/python3
export PYTHONPATH=$S/python-deps-20261203 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export DOTNET_ROOT=/homes/pst_prd/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
unset ANDES_EXP_CAND_DUMP ANDES_EXP_MULTIPEAK ANDES_EXP_PEAK_SSL
case $ARM in
  ctl) unset ANDES_EXP_SPAN_Q ;;
  span) export ANDES_EXP_SPAN_Q=0.99 ;;
  *) echo "unknown arm $ARM"; exit 2 ;;
esac
COMMIT=${SPAN_COMMIT:-$(cat $S/span2.commit)}
A=$XR/bin/pkspan2/andes
STUDIES=(di15 m9); SEEDS=(42 1 2)
i=$((${SLURM_ARRAY_TASK_ID:-1} - 1))
study_env() {
  case $1 in
    di15) FA=$DS/ProteoBench_Module_7/ProteoBenchFASTA_MixedSpecies_HYE.fasta; RAWD=$DS/PXD071205/raw; unset PB_EXPECTED
          run_of() { echo "LFQ_Astral_DIA_Optimized_DI_15min_250pg_Condition_$(echo A A A B B B | cut -d' ' -f$(($1 + 1)))_REP$(($1 % 3 + 1))"; } ;;
    m9) FA=$DS/ProteoBench_Module_9/ProteoBenchFASTA_DDAQuantification_noecoli.fasta; RAWD=$R/m9_cr18/raw; export PB_EXPECTED="HUMAN=0,YEAST=-2.585,ECOLI=-2"
        run_of() { echo "M9_250pg_Condition_$(echo A A A B B B | cut -d' ' -f$(($1 + 1)))_REP$(($1 % 3 + 1))"; } ;;
  esac
}
echo "arm $ARM stage $STAGE task ${SLURM_ARRAY_TASK_ID:-} host $(hostname) $(lscpu | grep '^Model name:' | sed 's/  */ /g')"
if [ "$STAGE" != build ] && [ "$STAGE" != eval ]; then
  [ "$(cat $XR/bin/pkspan2/COMMIT)" = "$COMMIT" ] || { echo "binary $(cat $XR/bin/pkspan2/COMMIT) is not $COMMIT"; exit 1; }
  echo "binary $COMMIT span_q=${ANDES_EXP_SPAN_Q:-off}"
fi
case $STAGE in
build)
  [ -d $XR/target/pkspan2 ] || cp -a $XR/target/pkmp3 $XR/target/pkspan2
  bash $XR/tools/build.sh pkspan2 $COMMIT $S/span2.bundle ;;
search)
  ST=${STUDIES[$((i / 6))]}; study_env $ST; RUN=$(run_of $((i % 6))); O=$R/pk_s79${ARM}_$ST; mkdir -p $O; cd $O
  /usr/bin/time -v -o $RUN.search.time $A --spectrum $RAWD/$RUN.raw --database $FA \
    --enzyme trypsin --max-missed-cleavages 1 --min-length 6 --max-length 30 --charge 1..5 \
    --fixed-mods "Carbamidomethyl (C)" --variable-mods "Oxidation (M)" --max-mods 1 \
    --dia --model hcd_astral_tryp --predict rt,ms2 --rescore --threads 16 \
    --quant-dir $O/q --output-pin $O/$RUN.pin > $RUN.search.log 2>&1
  RC=$?; echo "search $ST $RUN rc=$RC"; grep -E "ERROR|panicked|traced within" $RUN.search.log | cut -c1-260; grep -E "Elapsed|Maximum" $RUN.search.time; exit $RC ;;
extract)
  ST=${STUDIES[$((i / 6))]}; study_env $ST; RUN=$(run_of $((i % 6))); O=$R/pk_s79${ARM}_$ST; cd $O
  /usr/bin/time -v -o $RUN.extract.time $A quant extract --quant-dir $O/q --run $RUN --threads 16 > $RUN.extract.log 2>&1
  RC=$?; echo "extract $ST $RUN rc=$RC"; grep -E "ERROR|panicked|traced within" $RUN.extract.log | cut -c1-260; grep -E "Elapsed|Maximum" $RUN.extract.time; exit $RC ;;
finalize)
  ST=${STUDIES[$((i / 3))]}; study_env $ST; SEED=${SEEDS[$((i % 3))]}; O=$R/pk_s79${ARM}_$ST; F=$O/fin_s$SEED; rm -rf $F; mkdir -p $F
  /usr/bin/time -v -o $F/fin.time $A quant finalize --quant-dir $O/q -o $F/$ST --database $FA --seed $SEED --threads 16 > $F/fin.log 2>&1
  RC=$?; echo "finalize $ST s$SEED rc=$RC"; grep -E "ERROR|panicked" $F/fin.log | cut -c1-200 | head; grep -E "target precursors at q" $F/fin.log | cut -c1-200
  grep -E "Elapsed|Maximum" $F/fin.time; exit $RC ;;
rt)
  ST=${STUDIES[$((i / 3))]}; study_env $ST; SEED=${SEEDS[$((i % 3))]}; O=$R/pk_s79${ARM}_$ST; F=$O/fin_s$SEED
  /usr/bin/time -v -o $F/rt.time $PY $S/ta/rt_norm.py $O/q $F/$ST.dia_quant.parquet $F/rt > $F/rt.log 2>&1
  RC=$?; echo "rt $ST s$SEED rc=$RC"; grep '^stable0.5 ' $F/rt.log; exit $RC ;;
ent_search)
  DATA=$W/2026-11-17_01_test_dia-gap/data; FAE=$DATA/fasta/ProteoBenchFASTA_Entrapment_Human_with_contaminants_entrapment_pep.fasta
  O=$S/peak-recovery/ent-v2/s79$ARM; raw=$(printf '%02d' $((i + 1))); RUN=LFQ_Astral_DIA_15min_50ng_Human_$raw; mkdir -p $O; cd $O
  /usr/bin/time -v -o run$raw.time $A --spectrum $DATA/mzml/$RUN.mzML --database $FAE --enzyme nocleavage --fixed-mods "Carbamidomethyl (C)" --variable-mods "" \
    --charge 1..4 --min-length 7 --max-length 30 --dia --model hcd_astral_tryp --predict rt,ms2 --rescore --threads 14 --quant-dir $O/q --output-pin $O/run$raw.pin > run$raw.log 2>&1
  RC=$?; echo "ent search $RUN rc=$RC"; grep -E "ERROR|panicked|traced within" run$raw.log | cut -c1-260 | head -8; grep -E "Elapsed|Maximum" run$raw.time; exit $RC ;;
ent_extract)
  O=$S/peak-recovery/ent-v2/s79$ARM; raw=$(printf '%02d' $((i + 1))); RUN=LFQ_Astral_DIA_15min_50ng_Human_$raw; cd $O
  /usr/bin/time -v -o ext$raw.time $A quant extract --quant-dir $O/q --run $RUN --threads 14 > ext$raw.log 2>&1
  RC=$?; echo "ent extract $RUN rc=$RC"; grep -E "ERROR|panicked|traced within" ext$raw.log | cut -c1-260; grep -E "Elapsed|Maximum" ext$raw.time; exit $RC ;;
ent_finalize)
  DATA=$W/2026-11-17_01_test_dia-gap/data; FAE=$DATA/fasta/ProteoBenchFASTA_Entrapment_Human_with_contaminants_entrapment_pep.fasta
  O=$S/peak-recovery/ent-v2/s79$ARM; SEED=${SEEDS[$i]}; cd $O; rm -rf fin_s$SEED; mkdir -p fin_s$SEED
  /usr/bin/time -v -o fin_s$SEED/fin.time $A quant finalize --quant-dir $O/q -o fin_s$SEED/study --threads 14 --seed $SEED --database $FAE \
    --enzyme nocleavage --fixed-mods "Carbamidomethyl (C)" --variable-mods "" > fin_s$SEED/fin.log 2>&1
  RC=$?; echo "ent finalize s$SEED rc=$RC"; grep -E "ERROR|panicked" fin_s$SEED/fin.log | head -3; grep -E "Elapsed|Maximum" fin_s$SEED/fin.time; exit $RC ;;
ent_eval)
  cd $S/ta; for SEED in 42 1 2; do
    $PY entrap_report.py $S/peak-recovery/ent-v2/s79$ARM/fin_s$SEED/study.dia_quant.parquet --ratio 1 --cutoff 0.01 --tag _p_target --arm s79$ARM --seed $SEED || exit 1
  done > $S/peak-recovery/ent-v2/actual_report_s79$ARM.jsonl; grep '"scope": "pooled"' $S/peak-recovery/ent-v2/actual_report_s79$ARM.jsonl | grep '"class": "pooled"' ;;
eval)
  cd $S/ta; echo "eval scripts $(sha256sum id_compare.py paired_quant.py span_moves.py | cut -c1-12 | tr '\n' ' ')"
  for st in di15 m9; do
    study_env $st
    for s in 42 1 2; do
      echo "## ids $st s$s"
      $PY id_compare.py $R/diann_$st/report.parquet $R/pk_s79ctl_$st/fin_s$s/$st.dia_quant.parquet $R/pk_s79span_$st/fin_s$s/$st.dia_quant.parquet || echo FAILED
      echo "## quant $st s$s ctl vs span"
      $PY paired_quant.py $R/pk_s79ctl_$st/fin_s$s/rt/stable0.5.dia_quant.parquet $R/pk_s79span_$st/fin_s$s/rt/stable0.5.dia_quant.parquet || echo FAILED
      if [ $st = di15 ]; then
        echo "## moves $st s$s ctl vs span"
        $PY span_moves.py $R/pk_s79ctl_$st $R/pk_s79span_$st $st $s || echo FAILED
      fi
    done
  done ;;
esac
