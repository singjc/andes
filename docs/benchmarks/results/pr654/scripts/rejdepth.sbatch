#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=96G
#SBATCH -t 04:00:00
# How close are the rows andes writes and then rejects? dp_overlap3 showed that after eight slices
# the losses on CI-diapasef sit in the rejected column, 26.5 % of DIA-NN's sequences against 9.7 %
# never written, and the page says plainly that the rejected column is an upper bound on what better
# ranking could recover, because a sequence counts as written if any PIN row carries it, including a
# row from the wrong scan. This measures how much of that upper bound is real by reading the q value
# each rejected sequence actually reaches.
#
# Prediction, written before the numbers. If the rejected rows are mostly near the cut, their q
# values should pile up just above 0.01 and the rescorer is worth attacking. If they are mostly
# wrong-scan rows, the q values should spread towards 1 and the 26.5 % is largely unrecoverable. My
# expectation is the second, two thirds or more above q = 0.1, because the keep rule's own numbers
# say so: it takes the never-written share from 43 % to 4.5 % while the accepted share moves less
# than a point, which only makes sense if the rows it adds are far from winning.
set -uo pipefail
O=/nfs/research/juan/singj/pr654/r96/eval/rejdepth; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import glob, os
import pandas as pd

R = "/nfs/research/juan/singj/pr654/r96"
W = "/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/r96"
DN = f"{W}/diann/CI-diapasef/report.parquet"
if not os.path.exists(DN):
    DN = f"{W}/diann/CI-diapasef/report-first-pass.parquet"

def strip_mods(seq):
    """Bare sequence, as in dp_overlap3: flanking residues off, bracketed modifications dropped."""
    s = str(seq)
    if len(s) > 4 and s[1] == '.' and s[-2] == '.':
        s = s[2:-2]
    out = []; depth = 0
    for ch in s:
        if ch in '([':
            depth += 1
        elif ch in ')]':
            depth -= 1
        elif depth == 0 and ch.isalpha():
            out.append(ch)
    return ''.join(out)

dn = pd.read_parquet(DN)
cols = {c.lower(): c for c in dn.columns}
qc = cols.get('q.value', cols.get('q_value', cols.get('qvalue')))
pc = cols.get('modified.sequence', cols.get('modified_sequence'))
dn_set = {strip_mods(p) for p in dn[dn[qc] <= 0.01][pc]}
print("# CI-diapasef: how close are the rows andes writes and rejects?\n")
print(f"DIA-NN sequences at 1 % q, pooled over six runs: {len(dn_set):,}\n")

ARM = "retr-ms4-k300"
d = f"{R}/{ARM}/CI-diapasef"
print(f"Arm `{ARM}`, four mobility slices at depth 300, the deepest arm whose rescored tables are")
print("complete. The eight-slice pair is being recomputed after the fileset filled.\n")

# The best q value each sequence reaches, over every run, from the rescored target tables. A
# sequence absent from all of them never reached any q and is counted separately.
best = {}
for p in glob.glob(os.path.join(d, "study.*.percolator.target.psms.txt")):
    with open(p) as f:
        h = f.readline().rstrip("\n").split("\t")
        i_q, i_pep = h.index("q-value"), h.index("peptide")
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= max(i_q, i_pep):
                continue
            try:
                q = float(c[i_q])
            except ValueError:
                continue
            k = strip_mods(c[i_pep])
            if k in dn_set and (k not in best or q < best[k]):
                best[k] = q

accepted = sum(1 for q in best.values() if q <= 0.01)
rejected = {k: q for k, q in best.items() if q > 0.01}
absent = len(dn_set) - len(best)
print(f"Of DIA-NN's {len(dn_set):,} sequences, andes accepts {accepted:,}, writes and rejects")
print(f"{len(rejected):,}, and never scores {absent:,}.\n")

if rejected:
    s = pd.Series(list(rejected.values()))
    bands = [(0.01, 0.02), (0.02, 0.05), (0.05, 0.1), (0.1, 0.25), (0.25, 0.5), (0.5, 1.01)]
    print("| best q reached | sequences | share of the rejected |")
    print("|---|---|---|")
    for lo, hi in bands:
        n = int(((s > lo) & (s <= hi)).sum())
        print(f"| {lo:g} to {hi:g} | {n:,} | {100.0 * n / len(s):.1f} % |")
    print()
    near = int((s <= 0.05).sum())
    far = int((s > 0.1).sum())
    print(f"Within five times the cut (q <= 0.05): **{near:,}, {100.0 * near / len(s):.1f} %**. "
          f"Beyond q = 0.1: **{far:,}, {100.0 * far / len(s):.1f} %**.\n")
    print("The first figure is the part of the rejected column that a better rescorer could plausibly")
    print("reach. The second is the part that is far from the cut, where the row andes wrote is most")
    print("likely not the same event DIA-NN reported, so no amount of rescoring recovers it.\n")
EOF
echo "report written"
