#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=96G
#SBATCH -t 04:00:00
# The three-way split again, done from the files that are actually rescored. pinsource proved that
# the per-run `*.pin` is not the set of rows andes writes: on one CI-diapasef run it holds 753,902
# target sequences and is missing 18.2 % of what that run accepts, while the merged `study.*.pin`
# holds 2,841,700 and is missing none. dp_overlap2 and dp_overlap3 both built their written set from
# the per-run file, so their never-written column counted cross-run transfers as nomination
# failures.
#
# Reading the rescored tables alone avoids the question: a sequence that reaches any q was written
# and scored, and one that reaches none was not. That is cheaper than reading 10 GB study PINs and
# it cannot pick the wrong file. The cost is that "never scored" now means "no row survived to the
# rescorer", which is the quantity that matters anyway.
#
# Prediction, written before the arms are read: the never-scored column will be far smaller than
# dp_overlap3's never-written column at every slice count, single digits rather than tens of
# percent, and the slice dose-response will show up in the rejected column instead. If the
# never-scored column still falls steeply with slice count, then slicing really is a nomination fix
# and only the level was wrong.
set -uo pipefail
O=/nfs/research/juan/singj/pr654/r96/eval/rejsplit; mkdir -p $O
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
print("# CI-diapasef: accepted, scored and rejected, or never scored\n")
print(f"DIA-NN sequences at 1 % q, pooled over six runs: {len(dn_set):,}\n")
print("Built from the rescored tables alone, so no choice of PIN file can bias it. `pinsource` showed")
print("the per-run PIN misses 18.2 % of what a run accepts, which is the fault this replaces.\n")

ARMS = [
    ("baseline, 1 slice", "andes"),
    ("4 slices", "andes-ms4"),
    ("8 slices", "andes-ms8"),
    ("depth 300, 1 slice", "retr-ms1-k300"),
    ("depth 300, 4 slices", "retr-ms4-k300"),
    ("depth 300 plus keep, 1 slice", "pkeep-ms1-q1-k300"),
    ("depth 300 plus keep, 4 slices", "pkeep-ms4-q1-k300"),
]

print("| Arm | accepts | scored and rejected | of those, within q 0.05 | never scored |")
print("|---|---|---|---|---|")
for label, arm in ARMS:
    d = f"{R}/{arm}/CI-diapasef"
    tabs = glob.glob(os.path.join(d, "study.*.percolator.target.psms.txt"))
    if len(tabs) < 6:
        print(f"| {label} | incomplete: {len(tabs)}/6 rescored | | | |")
        continue
    best = {}
    for p in tabs:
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
    n = len(dn_set)
    acc = sum(1 for q in best.values() if q <= 0.01)
    rej = [q for q in best.values() if q > 0.01]
    near = sum(1 for q in rej if q <= 0.05)
    nev = n - len(best)
    print(f"| {label} | {acc:,} ({100.0 * acc / n:.1f} %) | {len(rej):,} "
          f"({100.0 * len(rej) / n:.1f} %) | {near:,} ({100.0 * near / n:.1f} %) | "
          f"{nev:,} ({100.0 * nev / n:.1f} %) |")
print()
print("The fourth column is the part of the rejected column a better rescorer could plausibly reach,")
print("as a share of all DIA-NN sequences. The columns sum to the whole set by construction, so no")
print("sequence can be counted twice, which the earlier scripts could not promise.\n")
EOF
echo "report written"
