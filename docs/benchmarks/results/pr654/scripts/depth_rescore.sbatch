#!/bin/bash
#SBATCH -p standard
#SBATCH -c 16
#SBATCH --mem=200G
#SBATCH -t 08:00:00
# Does extra retrieval depth win by adding rows, or by rescoring the rows that were already there?
# The strong score builds three of its four null terms from the spectrum's candidate pool, so a
# deeper pool can move the score of a row that both arms hold. This reads the stored PINs of the
# depth-100 and depth-300 arms, matches rows on (file, scan, label, peptide) and reports how many
# rows each arm holds alone, and the shift of RankScore on the rows both arms hold.
set -uo pipefail
R=/nfs/research/juan/singj/pr654/r96
O=/nfs/research/juan/singj/pr654/r96/eval/depthrescore; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import os, glob, statistics as st

R = "/nfs/research/juan/singj/pr654/r96"

def load(d):
    """(file, scan, label, peptide) -> RankScore, from every per-run PIN of an arm."""
    rows = {}
    pins = [p for p in glob.glob(os.path.join(d, "*.pin")) if not os.path.basename(p).startswith("study.")]
    for p in pins:
        with open(p) as f:
            head = f.readline().rstrip("\n").split("\t")
            i_lab, i_scan, i_file = head.index("Label"), head.index("ScanNr"), head.index("FileName")
            i_sc = head.index("RankScore")
            i_pep = head.index("Peptide") if "Peptide" in head else None
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) <= i_sc: continue
                pep = c[i_pep] if i_pep is not None else c[-2]
                rows[(c[i_file], c[i_scan], c[i_lab], pep)] = float(c[i_sc])
    return rows, len(pins)

print("# Depth 300 against depth 100: new rows or rescored rows?\n")
print("The strong score takes three of its four null terms from the spectrum's candidate pool, so a")
print("deeper pool can change the score of a row that both arms already hold. This compares the")
print("stored PINs row by row. Keys are (file, scan, label, peptide).\n")

for ds, a100, a300 in [("D6", "main-ms8", "retr-ms8-k300"), ("D8a", "main-ms8", "retr-ms8-k300")]:
    d1, d3 = f"{R}/{a100}/{ds}", f"{R}/{a300}/{ds}"
    if not (os.path.isdir(d1) and os.path.isdir(d3)):
        print(f"## {ds}: arm missing, skipped\n"); continue
    r1, n1 = load(d1); r3, n3 = load(d3)
    k1, k3 = set(r1), set(r3)
    both = k1 & k3
    diffs = [r3[k] - r1[k] for k in both]
    moved = sum(1 for d in diffs if abs(d) > 1e-9)
    print(f"## {ds} ({n1} and {n3} runs)\n")
    print(f"| Quantity | Value |")
    print(f"|---|---|")
    print(f"| rows at depth 100 | {len(k1):,} |")
    print(f"| rows at depth 300 | {len(k3):,} |")
    print(f"| rows both arms hold | {len(both):,} |")
    print(f"| rows only at depth 100 | {len(k1 - k3):,} |")
    print(f"| rows only at depth 300 | {len(k3 - k1):,} |")
    if diffs:
        ad = sorted(abs(d) for d in diffs)
        print(f"| shared rows whose score moved | {moved:,} ({100.0*moved/len(both):.1f} %) |")
        print(f"| median score shift | {st.median(diffs):+.4f} |")
        print(f"| median absolute shift | {ad[len(ad)//2]:.4f} |")
        print(f"| 90th percentile absolute shift | {ad[int(0.9*len(ad))]:.4f} |")
        print(f"| mean score shift | {st.fmean(diffs):+.4f} |")
        print(f"| score spread at depth 100 (stdev) | {st.pstdev(list(r1.values())):.4f} |")
    print()
EOF
echo "report written"
