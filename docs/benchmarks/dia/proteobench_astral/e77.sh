#!/bin/bash
# e77.sh <stage>: exp/dia-multipeak2 (rebased on main b8e0c3a6) offline peak-choice screen.
#   Pass 2 writes every candidate peak of every nominee (ANDES_EXP_CAND_DUMP); the per-run selector
#   stays off (ANDES_EXP_MULTIPEAK=0), so the searches' own outputs are the main-branch rows plus the
#   ten mt_* columns. peak_choice_screen.py (exp/trace-align) then ranks peak-choice rules, decoys included.
#   build | search (1-12: study x run) | screen (1-2: study) | ent_search (1-3) | ent_screen
set -uo pipefail
STAGE=$1
ROOT=/hps/nobackup/juan/pride/reanalysis
W=$ROOT/quantms-work/andes
XR=$W/2026-11-12_02_run_experiment-runner
R=$W/2026-11-30_11_test_dia-ion-quant/runs
S=/nfs/research/juan/singj/ionquant-20261130
DS=$ROOT/quantms-test-datasets/benchmarks/dia/OrbitrapAstral
PY=/hps/software/users/juan/pride/anaconda3/envs/techsdrf_env/bin/python3
export PYTHONPATH=$S/python-deps-20261203 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export DOTNET_ROOT=/homes/pst_prd/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
export ANDES_EXP_MULTIPEAK=0
COMMIT=${MP2_COMMIT:-$(cat $S/mp2.commit)}
A=$XR/bin/pkmp2/andes
STUDIES=(di15 m9)
i=$((${SLURM_ARRAY_TASK_ID:-1} - 1))
study_env() {
  case $1 in
    di15) FA=$DS/ProteoBench_Module_7/ProteoBenchFASTA_MixedSpecies_HYE.fasta; RAWD=$DS/PXD071205/raw
          run_of() { echo "LFQ_Astral_DIA_Optimized_DI_15min_250pg_Condition_$(echo A A A B B B | cut -d' ' -f$(($1 + 1)))_REP$(($1 % 3 + 1))"; } ;;
    m9) FA=$DS/ProteoBench_Module_9/ProteoBenchFASTA_DDAQuantification_noecoli.fasta; RAWD=$R/m9_cr18/raw
        run_of() { echo "M9_250pg_Condition_$(echo A A A B B B | cut -d' ' -f$(($1 + 1)))_REP$(($1 % 3 + 1))"; } ;;
  esac
}
echo "stage $STAGE task ${SLURM_ARRAY_TASK_ID:-} host $(hostname) $(lscpu | grep '^Model name:' | sed 's/  */ /g')"
if [ "$STAGE" != build ]; then
  [ "$(cat $XR/bin/pkmp2/COMMIT)" = "$COMMIT" ] || { echo "binary $(cat $XR/bin/pkmp2/COMMIT) is not $COMMIT"; exit 1; }
  echo "binary $COMMIT multipeak=$ANDES_EXP_MULTIPEAK"
fi
case $STAGE in
build)
  [ -d $XR/target/pkmp2 ] || cp -a $XR/target/pkmp $XR/target/pkmp2
  bash $XR/tools/build.sh pkmp2 $COMMIT $S/mp2.bundle ;;
search)
  ST=${STUDIES[$((i / 6))]}; study_env $ST; RUN=$(run_of $((i % 6))); O=$R/pk_cd_$ST; mkdir -p $O/dump; cd $O
  export ANDES_EXP_CAND_DUMP=$O/dump/$RUN
  /usr/bin/time -v -o $RUN.search.time $A --spectrum $RAWD/$RUN.raw --database $FA \
    --enzyme trypsin --max-missed-cleavages 1 --min-length 6 --max-length 30 --charge 1..5 \
    --fixed-mods "Carbamidomethyl (C)" --variable-mods "Oxidation (M)" --max-mods 1 \
    --dia --model hcd_astral_tryp --predict rt,ms2 --rescore --threads 16 \
    --quant-dir $O/q --output-pin $O/$RUN.pin > $RUN.search.log 2>&1
  RC=$?; echo "search $ST $RUN rc=$RC"; grep -E "ERROR|panicked|candidate dump|matched filter" $RUN.search.log | cut -c1-220
  grep -E "Elapsed|Maximum" $RUN.search.time; ls -la $O/dump/$RUN.* ; exit $RC ;;
screen)
  ST=${STUDIES[$i]}; O=$R/pk_cd_$ST
  /usr/bin/time -v -o $O/screen.time $PY $S/ta/peak_choice_screen.py $O/dump $R/diann_$ST/report.parquet $O/peak_choice_screen.json > $O/screen.log 2>&1
  RC=$?; echo "screen $ST rc=$RC"; tail -8 $O/screen.log; grep -E "Elapsed|Maximum" $O/screen.time; exit $RC ;;
ent_search)
  DATA=$W/2026-11-17_01_test_dia-gap/data; FAE=$DATA/fasta/ProteoBenchFASTA_Entrapment_Human_with_contaminants_entrapment_pep.fasta
  O=$S/peak-recovery/ent-v2/cd; raw=$(printf '%02d' $((i + 1))); RUN=LFQ_Astral_DIA_15min_50ng_Human_$raw; mkdir -p $O/dump; cd $O
  export ANDES_EXP_CAND_DUMP=$O/dump/run$raw
  /usr/bin/time -v -o run$raw.time $A --spectrum $DATA/mzml/$RUN.mzML --database $FAE --enzyme nocleavage --fixed-mods "Carbamidomethyl (C)" --variable-mods "" \
    --charge 1..4 --min-length 7 --max-length 30 --dia --model hcd_astral_tryp --predict rt,ms2 --rescore --threads 14 --quant-dir $O/q --output-pin $O/run$raw.pin > run$raw.log 2>&1
  RC=$?; echo "ent search $RUN rc=$RC"; grep -E "ERROR|panicked|candidate dump" run$raw.log | cut -c1-220 | head -8; grep -E "Elapsed|Maximum" run$raw.time; exit $RC ;;
ent_screen)
  O=$S/peak-recovery/ent-v2/cd
  /usr/bin/time -v -o $O/screen.time $PY $S/ta/peak_choice_screen.py $O/dump - $O/peak_choice_screen.json "$O/run*.pin" _p_target > $O/screen.log 2>&1
  RC=$?; echo "ent screen rc=$RC"; tail -6 $O/screen.log; grep -E "Elapsed|Maximum" $O/screen.time; exit $RC ;;
esac
