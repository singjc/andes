#!/bin/bash
#SBATCH -J pr654-build
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 02:00:00
set -euo pipefail
export CARGO_BUILD_JOBS=4
XR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-12_02_run_experiment-runner
B=/nfs/research/juan/singj/pr654/pr654.bundle
mkdir -p /nfs/research/juan/singj/pr654
cp -a "$XR/target/pkspan2" "$XR/target/pr654"
bash "$XR/tools/build.sh" pr654 43f29f529398800b01c10d3dc24ddd2255a18946 "$B"
sha256sum "$XR/bin/pr654/andes"
"$XR/bin/pr654/andes" --help > /nfs/research/juan/singj/pr654/pr654-help.txt
 grep -n -A4 -B2 -- '--model' /nfs/research/juan/singj/pr654/pr654-help.txt || true
lscpu | grep -E 'Model name|CPU\(s\)|Thread|Core|Socket'
