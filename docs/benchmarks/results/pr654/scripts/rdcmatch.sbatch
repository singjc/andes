#!/bin/bash
#SBATCH -p standard
#SBATCH -c 96
#SBATCH --mem=400G
#SBATCH --constraint=amd&local_3500g
#SBATCH -t 1-00:00:00
# One D6 run on the cleaned retrieval-depth branch, to compare its PIN with the stored retr-ms8-k300
# run. The clean branch drops a workspace rustfmt sweep and a perf commit with its own revert, so it
# must hold the same behaviour as the benchmarked 06bf126f. Same command line, same decoy seed, same
# 96 threads, same node type. An identical PIN says the cleanup kept the depth result.
set -uo pipefail
XR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-12_02_run_experiment-runner
P=/nfs/research/juan/singj/opendia/pridebench-20261130
REF=/nfs/research/juan/singj/pr654/r96/retr-ms8-k300/D6
O=/nfs/research/juan/singj/pr654/r96/rdc-pinmatch; mkdir -p $O
R=T20240509_LS_QPT015_4_200_DIA_075_H1E_A_S3-E1_1_4268
$XR/bin/rdc/andes --spectrum $P/data/D6/200SPD_DIA_075ng_Final/$R.d \
  --database $P/fasta/hye_fdrbench.fasta --enzyme trypsin --max-missed-cleavages 1 \
  --min-length 7 --max-length 30 --charge 2..4 --fixed-mods "Carbamidomethyl (C)" \
  --variable-mods "Oxidation (M)" --max-mods 1 --dia --dia-mobility-slices 8 \
  --fragment-index-top-k 300 --decoy-seed 42 --predict rt,ms2 \
  --rescore --threads 96 --quant-dir $O/q --output-pin $O/$R.pin > $O/$R.search.log 2>&1
echo "search rc=$?"
echo "rows clean $(wc -l < $O/$R.pin) reference $(wc -l < $REF/$R.pin)"
if cmp -s $O/$R.pin $REF/$R.pin; then echo "PIN IDENTICAL"; else
  echo "PIN DIFFERS"; diff <(cut -f1-3 $O/$R.pin) <(cut -f1-3 $REF/$R.pin) | head -6
fi
sha256sum $O/$R.pin $REF/$R.pin
