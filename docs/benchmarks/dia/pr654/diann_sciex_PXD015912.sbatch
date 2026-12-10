#!/usr/bin/env bash
#SBATCH --cpus-per-task=16
#SBATCH --mem=400G
#SBATCH --time=72:00:00
#SBATCH --output=/nfs/research/juan/singj/pr654/diann-sciex-%j.out
#SBATCH --error=/nfs/research/juan/singj/pr654/diann-sciex-%j.err
set -euo pipefail
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench
P=/nfs/research/juan/singj/opendia/pridebench-20261130
BIN=/nfs/research/juan/singj/pr654/diann-2.7.0
SIF=$P/sif/diann-2.2.0-dotnetsdk.sif
D=$W/sciex/PXD015912
O=$W/sciex/PXD015912/diann
F=$P/fasta/hye_fdrbench.fasta
mkdir -p "$O"
mapfile -t IN < <(find "$D" -maxdepth 1 -type f -name '*.wiff' | sort)
args=(); for f in "${IN[@]}"; do args+=(--f "$f"); done
printf '%s\n' "${IN[@]}" > "$O/inputs.txt"
sha256sum "$F" "$SIF" "$BIN/diann-linux" > "$O/hashes.txt"
SC=${TMPDIR:-/tmp}/diann27-sciex-$SLURM_JOB_ID; mkdir -p "$SC"
/usr/bin/time -v -o "$O/PXD015912.time" singularity exec --cleanenv --no-home --home "$SC:/tmp" --env TMPDIR=/tmp --bind "$P" --bind "$W" --bind "$BIN:/opt/diann" "$SIF" /opt/diann/diann-linux "${args[@]}" --fasta "$F" --fasta-search --predictor --gen-spec-lib --out "$O/report.parquet" --temp /tmp --threads 16 --verbose 1 > "$O/diann.log" 2>&1
