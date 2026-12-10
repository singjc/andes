#!/usr/bin/env bash
#SBATCH --output=/nfs/research/juan/singj/pr654/stage_sciex-%j.out
#SBATCH --error=/nfs/research/juan/singj/pr654/stage_sciex-%j.err
set -euo pipefail
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench
P=/nfs/research/juan/singj/opendia/pridebench-20261130
mkdir -p "$W/sciex/PXD015912" "$W/sciex/PXD030304" "$W/sciex/PXD002952"
# PXD015912 D10 is already staged on codon. Keep paired .wiff and .wiff.scan files.
for stem in 180807_8-D1_000EZ_0010R_M04_S_1 180807_8-D1_000EZ_0010Y_M04_S_2 180807_HEK-QCS_000F2_0010K_M04_S_1 180807_HEK-QCS_000F2_00113_M04_S_2 180821_8-D1_000EZ_0018Y_M03_S_1 180821_HEK-QCS_000F2_0018R_M03_S_1; do
  cp -p "$P/data/D10/$stem.wiff" "$W/sciex/PXD015912/"
  cp -p "$P/data/D10/$stem.wiff.scan" "$W/sciex/PXD015912/"
done
sha256sum "$W/sciex/PXD015912"/* > "$W/sciex/PXD015912/SHA256SUMS"
# The remaining datasets are downloaded by their dedicated jobs/scripts once FTP URLs are confirmed.
