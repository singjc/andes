#!/bin/bash
#SBATCH -p standard
#SBATCH -c 16
#SBATCH --mem=300G
#SBATCH -t 08:00:00
# What does the keep rule add to the PIN? The draft says it adds at most one row for each nominated
# peptidoform, which is a statement about the design and not a measurement. This reads the stored
# PINs of the baseline and keep arms, matches rows on (file, scan, label, peptide), and reports how
# many rows the keep adds, how many peptidoforms they belong to, and whether the rows the two arms
# share keep the same score.
set -uo pipefail
O=/nfs/research/juan/singj/pr654/r96/eval/keeprows_astral; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import os, glob, statistics as st

R = "/nfs/research/juan/singj/pr654/r96"

def load(d):
    rows = {}
    pins = [p for p in glob.glob(os.path.join(d, "*.pin")) if not os.path.basename(p).startswith("study.")]
    for p in pins:
        with open(p) as f:
            h = f.readline().rstrip("\n").split("\t")
            i_lab, i_scan, i_file = h.index("Label"), h.index("ScanNr"), h.index("FileName")
            i_sc, i_pep = h.index("RankScore"), h.index("Peptide")
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) <= max(i_sc, i_pep): continue
                rows[(c[i_file], c[i_scan], c[i_lab], c[i_pep])] = float(c[i_sc])
    return rows, len(pins)

print("# What the keep rule adds to the PIN\n")
print("Keys are (file, scan, label, peptide). The baseline is the same arm without the flag.\n")

for ds, base, keep in [("CI-astral", "retr-ms1-k300", "pkeep-ms1-q1-k300"),
                       ("CI-exploris", "retr-ms1-k300", "pkeep-ms1-q1-k300"),
                       ("D8a", "retr-ms8-k300", "pkeep-ms8-q1-k300")]:
    db, dk = f"{R}/{base}/{ds}", f"{R}/{keep}/{ds}"
    if not (os.path.isdir(db) and os.path.isdir(dk)):
        print(f"## {ds}: arm missing, skipped\n"); continue
    rb, nb = load(db); rk, nk = load(dk)
    kb, kk = set(rb), set(rk)
    added, lost, both = kk - kb, kb - kk, kb & kk
    # A peptidoform is the peptide string. Count how many added rows each one brings.
    per_pep = {}
    for (_f, _s, _l, pep) in added:
        per_pep[pep] = per_pep.get(pep, 0) + 1
    diffs = [rk[k] - rb[k] for k in both]
    moved = sum(1 for d in diffs if abs(d) > 1e-9)
    print(f"## {ds} ({nb} and {nk} runs)\n")
    print("| Quantity | Value |")
    print("|---|---|")
    print(f"| rows without the flag | {len(kb):,} |")
    print(f"| rows with the flag | {len(kk):,} |")
    print(f"| rows the flag adds | {len(added):,} |")
    print(f"| rows the flag removes | {len(lost):,} |")
    print(f"| peptidoforms behind the added rows | {len(per_pep):,} |")
    if per_pep:
        v = sorted(per_pep.values())
        print(f"| added rows for each such peptidoform, median | {v[len(v)//2]} |")
        print(f"| added rows for each such peptidoform, largest | {v[-1]} |")
        print(f"| peptidoforms with exactly one added row | {sum(1 for x in v if x == 1):,} ({100.0*sum(1 for x in v if x==1)/len(v):.1f} %) |")
    if diffs:
        print(f"| shared rows whose score moved | {moved:,} ({100.0*moved/len(both):.2f} %) |")
        print(f"| mean score shift on shared rows | {st.fmean(diffs):+.4f} |")
    print()
EOF
echo "report written"
