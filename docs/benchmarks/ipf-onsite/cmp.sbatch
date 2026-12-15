#!/bin/bash
#SBATCH -t 02:00:00
#SBATCH --mem=200G
#SBATCH -c 4
#SBATCH -J ipf-onsite-cmp
#SBATCH -o /nfs/research/juan/singj/ipf-onsite-20261215/logs/cmp.%j.out
# cmp.sbatch: content comparison of the parquet outputs of main and the onsite branch (the files
# differ byte-wise; this checks whether any column or row differs).
N=/nfs/research/juan/singj/ipf-onsite-20261215
PY=/hps/software/users/juan/pride/anaconda3/bin/python3
cd $N/runs
for c in dia dda; do
  for f in $c.statistics.parquet qpx/protein_groups.parquet qpx/proteins.parquet qpx/psms.parquet qpx/search_params.parquet; do
    echo "== $c $f"; $PY $N/scripts/cmp_parquet.py $c/main/$f $c/ipf/$f 2>&1 | cut -c1-600
  done
done
