#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 12:00:00
# grade96.sbatch DS [TOOLS] [OUT]: grade every finished tool output of one dataset in $W/r96 with eval_bench.py (FDRBench paired
# entrapment FDP, counts, ratio accuracy for mixed-species designs) into $R/eval/OUT.json (OUT defaults to DS, TOOLS to
# "andes diann opendia"; the mobility-slice sweep passes "andes andes-ms4 andes-ms8 andes-ms16 diann" and ms/DS). Each arm is read from the
# /nfs/research root R when it finished there, else from the first-attempt root W on /hps/nobackup.
set -uo pipefail
DS=$1; TOOLS=${2:-andes diann opendia}; OUT=${3:-$DS}
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/r96
R=${R96_ROOT:-/nfs/research/juan/singj/pr654/r96}
P=/nfs/research/juan/singj/opendia/pridebench-20261130; CI=/nfs/research/juan/singj/opendia/ci-benchmark
# The techsdrf_env conda env was removed from codon after the first run. The base anaconda3 python (3.10.4) carries
# pandas 2.2.2 and pyarrow 20.0.0, which is all eval_bench.py needs. The vendored python-deps tree is cp311 only, so it
# must stay off PYTHONPATH here or it shadows the working pandas with modules this interpreter cannot load.
PY=/hps/software/users/juan/pride/anaconda3/bin/python3
unset PYTHONPATH
export OPENBLAS_NUM_THREADS=1
case $DS in
  D1|D2) DES=pxd028735 ;;
  CI-diapasef) DES=pxd028735 ;;
  D3|CI-exploris|CI-astral) DES=pxd046444 ;;
  PXD002952) DES=pxd002952 ;;
  *) DES=- ;;
esac
case $DS in CI-*) FA=$CI/fasta/hye_fdrbench.fasta ;; *) FA=$(awk -F= '/^fasta=/{print $2}' $(ls $R/*/$DS/metadata.txt $W/*/$DS/metadata.txt 2>/dev/null | head -1)) ;; esac
ARGS=()
for t in $TOOLS; do
  for root in $R $W; do
    grep -q "exit=0" $root/$t/$DS/summary.txt 2>/dev/null && { ARGS+=($root/$t/$DS $FA $DES); break; }
  done
done
mkdir -p $(dirname $R/eval/$OUT.json)
sacct -S 2026-12-10T10:50 -u pst_prd -n -P -o JobID,JobName,State,Elapsed,TotalCPU,MaxRSS,NodeList | grep -E "b96" > $R/eval/sacct.txt
cd /nfs/research/juan/singj/pr654/eval
$PY eval_bench.py $R/eval/$OUT.json "${ARGS[@]}"
