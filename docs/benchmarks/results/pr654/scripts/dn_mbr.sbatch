#!/bin/bash
#SBATCH -J dnmbr
#SBATCH -t 0:25:00
#SBATCH --mem=48G
#SBATCH -c 4
#SBATCH -o /nfs/research/juan/singj/pr654/r96/eval/dnmbr/slurm-%j.out
set -u
O=/nfs/research/juan/singj/pr654/r96/eval/dnmbr
mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'PY' > $O/report.md 2>&1
import os
import pandas as pd
W = "/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/r96"
print("# How much of DIA-NN's diaPASEF count is match between runs?\n")
for ds in ["CI-diapasef", "D8a", "D6", "D1", "CI-exploris"]:
    for tag, f in [("final (MBR)", "report.parquet"), ("first pass", "report-first-pass.parquet")]:
        p = f"{W}/diann/{ds}/{f}"
        if not os.path.exists(p):
            print(f"| {ds} | {tag} | file absent |")
            continue
        d = pd.read_parquet(p, columns=["Q.Value", "Modified.Sequence", "Precursor.Charge", "Run"])
        d = d[d["Q.Value"] <= 0.01]
        nruns = d["Run"].nunique()
        per = d.groupby("Run").size()
        uniq = d.groupby(["Modified.Sequence", "Precursor.Charge"]).ngroups
        print(f"| {ds} | {tag} | {nruns} runs | per run median {per.median():,.0f} | "
              f"max {per.max():,} | distinct precursors {uniq:,} |")
    print()
PY
echo done
