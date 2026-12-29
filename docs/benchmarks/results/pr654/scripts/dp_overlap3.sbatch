#!/bin/bash
#SBATCH -p standard
#SBATCH -c 16
#SBATCH --mem=300G
#SBATCH -t 08:00:00
# SUPERSEDED, DO NOT RERUN FOR THE NEVER-WRITTEN COLUMN. This script builds its written set from the
# per-run `*.pin` files, and pinsource.sbatch showed that file is missing 18.2 % of what a run goes
# on to accept, because cross-run transfer writes into the merged `study.*.pin` afterwards. Its
# third column therefore overstates the nomination hole. Use rejsplit.sbatch, which reads the
# rescored tables alone and cannot pick the wrong file.
# Does slicing close the nomination hole, or does it move the loss to ranking? dp_overlap2 read two
# one-slice arms and found 52.2 % of the DIA-NN precursors never got a row written at any q. Slicing
# is worth +70.6 % on this set, 20x either flag, so the obvious question is which of the two classes
# it drains. This reads the same three-way split across the slice dose-response, 1 / 4 / 8 slices,
# with and without each flag, so nomination and ranking losses can be tracked against slice count.
#
# Prediction, written before the numbers land: slicing is a nomination fix, so the third column
# should fall steeply with slice count while the second column stays flat or grows, because a
# precursor that gets nominated for the first time still has to survive the rescorer. If instead
# the second column falls too, then the slices are changing the score, not only the candidate pool.
set -uo pipefail
O=/nfs/research/juan/singj/pr654/r96/eval/dpoverlap3; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import os, glob
import pandas as pd

R = "/nfs/research/juan/singj/pr654/r96"
W = "/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/r96"
DN = f"{W}/diann/CI-diapasef/report.parquet"
if not os.path.exists(DN):
    DN = f"{W}/diann/CI-diapasef/report-first-pass.parquet"

def strip_mods(seq):
    """Compare by bare sequence and charge.

    DIA-NN writes UniMod in brackets, as in AAC(UniMod:4)AA. andes writes flanking residues and a
    mass shift without brackets, as in K.VYMKM+15.99492PLLPR.R, so the brackets rule is not enough:
    the flanking K and R must come off first, and a +15.99492 leaves no letters behind anyway. An
    earlier run of this script kept the flanking residues and matched 7 precursors out of 94,885,
    which is how the mistake was found.
    """
    s = str(seq)
    if len(s) > 4 and s[1] == '.' and s[-2] == '.':
        s = s[2:-2]
    out = []; depth = 0
    for ch in s:
        if ch in '([': depth += 1
        elif ch in ')]': depth -= 1
        elif depth == 0 and ch.isalpha(): out.append(ch)
    return ''.join(out)

dn = pd.read_parquet(DN)
cols = {c.lower(): c for c in dn.columns}
qc = cols.get('q.value', cols.get('q_value', cols.get('qvalue')))
pc = cols.get('modified.sequence', cols.get('modified_sequence'))
zc = cols.get('precursor.charge', cols.get('precursor_charge'))
rc = cols.get('run', cols.get('file.name', cols.get('file_name')))
print("# CI-diapasef: where the gap sits\n")
print(f"DIA-NN report `{os.path.basename(DN)}`, columns q={qc} peptide={pc} charge={zc} run={rc}\n")
dn = dn[dn[qc] <= 0.01]
dn_set = {strip_mods(str(p)) for p in dn[pc]}
print(f"DIA-NN sequences at 1 % q, pooled over runs, by stripped sequence: {len(dn_set):,}\n")
print("The key is the stripped sequence, not the precursor. dp_overlap2 keyed on sequence and charge,")
print("which this run cannot do: the rescored tables of the older arms (`andes`, `andes-ms4`) have no")
print("`charge` column, only the newer ones do, and the PSMId does not carry a charge that can be read")
print("out of it. Dropping charge for every arm keeps the arms exactly comparable with each other,")
print("which is what this table is for, and makes the counts here differ from dp_overlap2's, since two")
print("charge states of one sequence now count once.\n")

def andes_sets(d):
    """written: any target PIN row. accepted: q <= 1 % in the rescored tables."""
    written = set(); accepted = set()
    for p in glob.glob(os.path.join(d, "*.pin")):
        if os.path.basename(p).startswith("study."): continue
        with open(p) as f:
            h = f.readline().rstrip("\n").split("\t")
            i_lab, i_pep = h.index("Label"), h.index("Peptide")
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) <= i_pep or c[i_lab] != "1": continue
                written.add(strip_mods(c[i_pep]))
    for p in glob.glob(os.path.join(d, "study.*.percolator.target.psms.txt")):
        with open(p) as f:
            h = f.readline().rstrip("\n").split("\t")
            i_q, i_pep = h.index("q-value"), h.index("peptide")
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) <= max(i_q, i_pep): continue
                try:
                    if float(c[i_q]) <= 0.01: accepted.add(strip_mods(c[i_pep]))
                except ValueError:
                    pass
    return written, accepted

print("| Arm | DIA-NN sequences andes accepts | writes a row but rejects | never writes a row |")
print("|---|---|---|---|")
ARMS = [
    ("baseline, 1 slice", "andes"),
    ("4 slices", "andes-ms4"),
    ("8 slices", "andes-ms8"),
    ("depth 300, 1 slice", "retr-ms1-k300"),
    ("depth 300, 4 slices", "retr-ms4-k300"),
    ("depth 300, 8 slices", "retr-ms8-k300"),
    ("depth 300 plus keep, 1 slice", "pkeep-ms1-q1-k300"),
    ("depth 300 plus keep, 4 slices", "pkeep-ms4-q1-k300"),
    ("depth 300 plus keep, 8 slices", "pkeep-ms8-q1-k300"),
]
for label, arm in ARMS:
    d = f"{R}/{arm}/CI-diapasef"
    # An arm still running has PIN files for the runs it finished and no rescored table yet. Such an
    # arm must be skipped and said to be skipped, not reported from a part of its runs, because the
    # three classes are counted over the pooled set and a missing run moves precursors from the
    # first column into the third.
    npin = len(glob.glob(os.path.join(d, "*.pin")))
    npsm = len(glob.glob(os.path.join(d, "study.*.percolator.target.psms.txt")))
    if not os.path.isdir(d) or npin < 12 or npsm < 6:
        print(f"| {label} | incomplete: {npin}/12 PIN, {npsm}/6 rescored | | |"); continue
    written, accepted = andes_sets(d)
    acc = len(dn_set & accepted)
    rej = len((dn_set & written) - accepted)
    nev = len(dn_set - written)
    tot = len(dn_set)
    print(f"| {label} | {acc:,} ({100.0*acc/tot:.1f} %) | {rej:,} ({100.0*rej/tot:.1f} %) | {nev:,} ({100.0*nev/tot:.1f} %) |")
print()
print("A row in the second column is a ranking loss: andes scored the precursor and the rescorer put")
print("it below the cut. A row in the third column is a nomination loss: the fragment index never")
print("returned the candidate, or the per-scan cut dropped it, so no q value could reach it.")
print()
print("Read the third column down each group of slice counts. That is the nomination hole, and it is")
print("the one slicing is meant to drain. The second column is the work left for the rescorer after")
print("the pool is fixed, and a flag that only reorders cannot touch the third column at all.")
EOF
echo "report written"
