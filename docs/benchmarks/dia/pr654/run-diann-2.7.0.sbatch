#!/bin/bash
#SBATCH -c 16
#SBATCH --mem=400G
#SBATCH -t 72:00:00
#SBATCH -o /nfs/research/juan/singj/pr654/diann-%A_%a.out
set -uo pipefail
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench
P=/nfs/research/juan/singj/opendia/pridebench-20261130
CI=/nfs/research/juan/singj/opendia/ci-benchmark
BIN=/nfs/research/juan/singj/pr654/diann-2.7.0
SIF=$P/sif/diann-2.2.0-dotnetsdk.sif
DS=${1:?dataset}
case "$DS" in
 D1) DB=$P/fasta/hye_fdrbench.fasta; IN=("$P"/data/D1/*.d/*d) ;;
 D2) DB=$P/fasta/hye_fdrbench.fasta; IN=("$P"/data/D2/*.raw) ;;
 D3) DB=$P/fasta/hye_fdrbench.fasta; IN=("$P"/data/D3/*.raw) ;;
 D4) DB=$P/fasta/human_fdrbench.fasta; IN=("$P"/data/D4/*.raw) ;;
 D5) DB=$P/fasta/mouse_fdrbench.fasta; IN=("$P"/data/D5/*.raw) ;;
 D6) DB=$P/fasta/hye_fdrbench.fasta; IN=($(for z in 200SPD_DIA_075ng_Final 200SPD_DIA_1_5ng 200SPD_DIA_3ng 200SPD_DIA_15ng; do printf '%s\n' "$P/data/D6/$z"/*.d/*d | head -1; done));;
 D7) DB=$P/fasta/he_fdrbench.fasta; IN=("$P"/data/D7/*.raw) ;;
 D8a) DB=$P/fasta/human_fdrbench.fasta; IN=(/nfs/research/juan/singj/opendia/evshare-20261126/data/*.7546.d/*d) ;;
 CI-diapasef) DB=$CI/fasta/hye_fdrbench.fasta; IN=("$CI"/data/diapasef/*.d/*d) ;;
 CI-exploris) DB=$CI/fasta/hye_fdrbench.fasta; IN=("$CI"/data/exploris/*.raw) ;;
 CI-astral) DB=$CI/fasta/hye_fdrbench.fasta; IN=("$CI"/data/astral/*.raw) ;;
 *) echo "unknown dataset $DS" >&2; exit 2;;
esac
O=$W/diann/$DS; mkdir -p "$O" "$W/logs"
F=(); for i in "${IN[@]}"; do F+=(--f "$i"); done
printf '%s\n' "${IN[@]}" > "$O/inputs.txt"
sha256sum "$DB" "$SIF" > "$O/hashes.txt"
SC=${TMPDIR:-/tmp}/diann27-$SLURM_JOB_ID; mkdir -p "$SC"
/usr/bin/time -v -o "$O/time.txt" singularity exec --cleanenv --no-home --home "$SC:/tmp" --env TMPDIR=/tmp \
 --bind "$P" --bind "$CI" --bind "$BIN:/opt/diann" --bind "$W" \
 "$SIF" /opt/diann/diann-linux "${F[@]}" --fasta "$DB" --fasta-search --predictor \
 --gen-spec-lib --out "$O/report.parquet" --temp /tmp --threads 16 --verbose 1 > "$O/diann.log" 2>&1
rc=$?
printf '%s exit=%s wall=%s rss_kb=%s\n' "$DS" "$rc" "$(grep 'Elapsed' "$O/time.txt" | awk '{print $NF}')" "$(grep 'Maximum resident' "$O/time.txt" | awk '{print $NF}')" | tee "$O/run-summary.txt"
rm -rf "$SC"
exit "$rc"
