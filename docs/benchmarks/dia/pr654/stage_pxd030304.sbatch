#!/usr/bin/env bash
#SBATCH --output=/nfs/research/juan/singj/pr654/stage_pxd030304-%j.out
#SBATCH --error=/nfs/research/juan/singj/pr654/stage_pxd030304-%j.err
set -euo pipefail
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/sciex/PXD030304
mkdir -p "$W"
curl --fail --retry 3 --continue-at - -o "$W/190614.zip" ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2022/07/PXD030304/190614.zip
unzip -l "$W/190614.zip" | head -20
sha256sum "$W/190614.zip" > "$W/SHA256SUMS"
