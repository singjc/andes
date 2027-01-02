#!/bin/bash
#SBATCH -p standard
#SBATCH -c 96
#SBATCH --mem=400G
#SBATCH --constraint=amd&local_3500g
#SBATCH -t 1-00:00:00
# jobprof.sbatch TOOL DS: reruns the stored arm r96/TOOL/DS (its own andes_job.sh, binary and
# inputs) into r96/jobprof-TOOL/DS, sampling every 10 s the summed RSS of the andes processes and
# the step that runs (search, quant extract, quant finalize), so each step's peak is measured.
set -eu
TOOL=$1; DS=$2
R=/nfs/research/juan/singj/pr654/r96
SRC=$R/$TOOL/$DS
O=$R/jobprof-$TOOL/$DS
test ! -e $O || { echo "exists $O"; exit 1; }
mkdir -p $O
SC=${TMPDIR:-/tmp}/jobprof-$SLURM_JOB_ID; mkdir -p $SC
# The stored script writes to SRC and to its own job's scratch; point both at this job's dirs.
sed -e "s|$SRC|$O|g" -e "s|/tmp/b96m-[0-9]*/|$SC/|g" $SRC/andes_job.sh > $O/andes_job.sh
grep -c "$SRC" $O/andes_job.sh && { echo "source path left in the script"; exit 1; } || true
export DOTNET_ROOT=/homes/pst_prd/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
t0=$(date +%s)
( while :; do
    ps -C andes -o rss=,args= | awk -v t=$(( $(date +%s) - t0 )) '
      { s += $1; if ($1 > m) { m = $1; step = ($3 == "quant") ? "quant-" $4 : "search" } }
      END { printf "%d\t%.1f\t%s\n", t, s / 1048576, (s > 0 ? step : "-") }'
    sleep 10
  done ) > $O/rss.tsv &
sampler=$!
/usr/bin/time -v bash $O/andes_job.sh 2> $O/time.txt || true
kill $sampler
awk -F'\t' '{ if ($2 > p[$3]) p[$3] = $2 } END { for (k in p) printf "peak %s %.1f GB\n", k, p[k] }' $O/rss.tsv | sort
grep -E "Elapsed|Maximum resident|Exit status" $O/time.txt
