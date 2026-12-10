#!/usr/bin/env bash
#SBATCH --output=/nfs/research/juan/singj/pr654/stage_pxd002952-%j.out
#SBATCH --error=/nfs/research/juan/singj/pr654/stage_pxd002952-%j.err
set -euo pipefail
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/sciex/PXD002952
mkdir -p "$W"
while read -r u; do
  case "$u" in ftp://*) curl --fail --retry 3 --continue-at - -o "$W/${u##*/}" "$u";; esac
done < /nfs/research/juan/singj/pr654/PXD002952.urls.txt
sha256sum "$W"/* > "$W/SHA256SUMS"
