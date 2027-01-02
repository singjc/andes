#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 12:00:00
# spillcmp.sbatch DS A B [C]: byte-compares every PIN of arm A on DS with the same PIN of arm B
# (and of arm C when given), and prints each PIN's sha256, so an exact change is checked on the
# full set. Writes r96/eval/spillcmp-<DS>.txt, or SPILLCMP_OUT when set.
set -u
DS=$1; A=$2; B=$3; C=${4:-}
R=/nfs/research/juan/singj/pr654/r96
OUT=${SPILLCMP_OUT:-$R/eval/spillcmp-$DS.txt}
{
  echo "dataset $DS arms $A $B $C job ${SLURM_JOB_ID:-}"
  n=0; bad=0
  for p in $R/$A/$DS/*.pin; do
    f=$(basename "$p")
    for X in $B $C; do
      n=$((n + 1))
      if cmp -s "$p" "$R/$X/$DS/$f"; then echo "SAME $f $A $X"; else echo "DIFF $f $A $X"; bad=$((bad + 1)); fi
    done
    sha256sum "$p" | cut -c1-16 | sed "s|^|sha $f |"
  done
  echo "compared $n, differing $bad"
} > "$OUT" 2>&1
cat "$OUT"
