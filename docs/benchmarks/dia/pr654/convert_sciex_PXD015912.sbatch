#!/usr/bin/env bash
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=/nfs/research/juan/singj/pr654/msconvert-sciex-%j.out
#SBATCH --error=/nfs/research/juan/singj/pr654/msconvert-sciex-%j.err
set -euo pipefail
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench
P=/nfs/research/juan/singj/opendia/pridebench-20261130
D=$W/sciex/PXD015912
O=$W/sciex/PXD015912/mzml
mkdir -p "$O"
for f in "$D"/*.wiff; do n=$(basename "$f" .wiff); singularity exec --cleanenv --bind "$D:/in" --bind "$O:/out" "$P/sif/pwiz-msconvert.sif" wine64_anyuser /wineprefix64/drive_c/pwiz/msconvert.exe "/in/$n.wiff" --mzML --32 --zlib --outdir /out --outfile "$n.mzML"; done
