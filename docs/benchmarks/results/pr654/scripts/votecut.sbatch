#!/bin/bash
#SBATCH -p standard
#SBATCH -c 96
#SBATCH --mem=400G
#SBATCH --constraint=amd&local_3500g
#SBATCH -t 1-00:00:00
# votecut.sbatch: what the DIA retrieval depth cut discards, on the 400 ng HeLa run (D8a).
#
# Slot vcd carries diag/dia-vote-cut, which counts for every spectrum whether the candidates the
# depth cut drops are tied with the last one it keeps or strictly weaker on the matched-ion vote.
# Ties mean a parameter-free rule ("keep the ties") can replace --fragment-index-top-k. Strictly
# weaker means the vote's own bias towards long peptides is what to change instead.
#
# Two arms, the same file and seed: the default depth of 100, and 300, so the shape of the cut can
# be read at both. Everything else is the benchmark's own command line.
set -uo pipefail
XR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-12_02_run_experiment-runner
EV=/nfs/research/juan/singj/opendia/evshare-20261126
P=/nfs/research/juan/singj/opendia/pridebench-20261130
O=/nfs/research/juan/singj/pr654/r96/votecut; mkdir -p $O
R=20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546

run() {
  local tag=$1; shift
  RUST_LOG=info $XR/bin/vcd/andes --spectrum $EV/data/$R.d \
    --database $P/fasta/human_fdrbench.fasta --enzyme trypsin --max-missed-cleavages 1 \
    --min-length 7 --max-length 30 --charge 2..4 --fixed-mods "Carbamidomethyl (C)" \
    --variable-mods "Oxidation (M)" --max-mods 1 --dia --dia-mobility-slices 1 \
    "$@" --decoy-seed 42 --predict rt,ms2 \
    --rescore --threads 96 --quant-dir $O/q_$tag --output-pin $O/$tag.pin \
    > $O/$tag.search.log 2>&1
  echo "$tag rc=$? rows=$(wc -l < $O/$tag.pin 2>/dev/null)"
  grep -h 'INFO  votecut' $O/$tag.search.log | tail -1
}

run k100
run k300 --fragment-index-top-k 300

echo "=== last votecut line of each arm"
for t in k100 k300; do echo "-- $t"; grep -h 'INFO  votecut' $O/$t.search.log | tail -1; done
