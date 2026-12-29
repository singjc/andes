#!/bin/bash
#SBATCH -p standard
#SBATCH -c 96
#SBATCH --mem=400G
#SBATCH --constraint=amd&local_3500g
#SBATCH -t 0-06:00:00
# k0width.sbatch: a precursor's own 1/K0 peak width on each diaPASEF set.
#
# Slot vln2 logs dia-k0-width during the calibration pass: the intensity-weighted 1/K0 spread of the
# MS1 peaks within the gate tolerance of each confident anchor, measured over the gate scans rather
# than a mobility slice, so it does not depend on the slicing in force. That is the denominator a
# derived mobility slice count needs, and the gate margin cannot serve as one because it is measured
# against the slice.
#
# One run of each set at one slice, which is where the margin reads 0.0000 and so where the two
# quantities differ most. The line appears early, during calibration, so the log can be read before
# the search finishes.
set -uo pipefail
XR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-12_02_run_experiment-runner
P=/nfs/research/juan/singj/opendia/pridebench-20261130
EV=/nfs/research/juan/singj/opendia/evshare-20261126
CI=/nfs/research/juan/singj/opendia/ci-benchmark
O=/nfs/research/juan/singj/pr654/r96/k0width; mkdir -p $O
B=$XR/bin/vln2/andes

one() {
  local tag=$1 spec=$2 fa=$3
  RUST_LOG=info timeout 3600 $B --spectrum "$spec" --database "$fa" \
    --enzyme trypsin --max-missed-cleavages 1 --min-length 7 --max-length 30 --charge 2..4 \
    --fixed-mods "Carbamidomethyl (C)" --variable-mods "Oxidation (M)" --max-mods 1 \
    --dia --dia-mobility-slices 1 --decoy-seed 42 --predict rt,ms2 \
    --threads 96 --output-pin $O/$tag.pin > $O/$tag.log 2>&1
  echo "$tag rc=$?"
  grep -hE 'dia-k0-width|dia-ms1-mobility' $O/$tag.log | head -2
}

one D8a "$(ls -d $EV/data/*HeLa_400ng_diaPASEF*.d | head -1)" $P/fasta/human_fdrbench.fasta
one D6 "$(ls -d $P/data/D6/200SPD_DIA_075ng_Final/*.d | head -1)" $P/fasta/hye_fdrbench.fasta
one D1 "$(ls -d $P/data/D1/*.d | head -1)" $P/fasta/hye_fdrbench.fasta
one CI-diapasef "$(ls -d $CI/data/diapasef/*.d | head -1)" $CI/fasta/hye_fdrbench.fasta

echo "=== widths"
for t in D8a D6 D1 CI-diapasef; do
  echo "-- $t"
  grep -hE 'dia-k0-width|dia-ms1-mobility' $O/$t.log 2>/dev/null | head -2
done
