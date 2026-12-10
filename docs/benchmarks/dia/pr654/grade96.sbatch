#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 12:00:00
# grade96.sbatch DS: grade every finished tool output of one dataset in $W/r96 with eval_bench.py (FDRBench paired
# entrapment FDP, counts, ratio accuracy for mixed-species designs) into $W/r96/eval/DS.json.
set -uo pipefail
DS=$1
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/r96
P=/nfs/research/juan/singj/opendia/pridebench-20261130; CI=/nfs/research/juan/singj/opendia/ci-benchmark
PY=/hps/software/users/juan/pride/anaconda3/envs/techsdrf_env/bin/python3
export PYTHONPATH=/nfs/research/juan/singj/ionquant-20261130/python-deps-20261203 OPENBLAS_NUM_THREADS=1
case $DS in
  D1|D2) DES=pxd028735 ;;
  CI-diapasef) DES=pxd028735 ;;
  D3|CI-exploris|CI-astral) DES=pxd046444 ;;
  PXD002952) DES=pxd002952 ;;
  *) DES=- ;;
esac
case $DS in CI-*) FA=$CI/fasta/hye_fdrbench.fasta ;; *) FA=$(awk -F= '/^fasta=/{print $2}' $W/andes/$DS/metadata.txt) ;; esac
ARGS=()
for t in andes diann opendia; do
  grep -q "exit=0" $W/$t/$DS/summary.txt $W/$t/$DS/summary_finalize.txt 2>/dev/null && ARGS+=($W/$t/$DS $FA $DES)
done
mkdir -p $W/eval
sacct -S 2026-12-10T10:50 -u pst_prd -n -P -o JobID,JobName,State,Elapsed,TotalCPU,MaxRSS,NodeList | grep -E "b96" > $W/eval/sacct.txt
cd /nfs/research/juan/singj/pr654/eval
$PY eval_bench.py $W/eval/$DS.json "${ARGS[@]}"
