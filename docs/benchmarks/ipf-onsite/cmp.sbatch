#!/bin/bash
#SBATCH -t 02:00:00
#SBATCH --mem=200G
#SBATCH -c 4
#SBATCH -J ipf-onsite-cmp
#SBATCH -o /nfs/research/juan/singj/ipf-onsite-20261215/logs/cmp.%j.out
# cmp.sbatch [TAG]: content comparison of the parquet outputs of main and the onsite branch build
# TAG (default ipf). The files differ byte-wise; this checks whether any column or row differs,
# and whether the text outputs are byte-identical.
N=/nfs/research/juan/singj/ipf-onsite-20261215
PY=/hps/software/users/juan/pride/anaconda3/bin/python3
TAG=${1:-ipf}
cd $N/runs
for c in dia dda; do
  for f in $(cd $c/main && find . -type f \( -name '*.tsv' -o -name '*.pin' -o -name '*.txt' -o -name '*dia_pass2.parquet' \) | sort); do
    cmp -s $c/main/$f $c/$TAG/$f && echo "same $c $f" || echo "DIFF $c $f"
  done
  for f in $c.statistics.parquet qpx/protein_groups.parquet qpx/proteins.parquet qpx/psms.parquet qpx/search_params.parquet; do
    echo "== $c $f"; $PY $N/scripts/cmp_parquet.py $c/main/$f $c/$TAG/$f 2>&1 | cut -c1-600
  done
done
