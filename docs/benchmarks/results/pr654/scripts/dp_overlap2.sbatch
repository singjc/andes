#!/bin/bash
#SBATCH -p standard
#SBATCH -c 16
#SBATCH --mem=300G
#SBATCH -t 08:00:00
# SUPERSEDED, DO NOT RERUN FOR THE NEVER-WRITTEN COLUMN. Its written set comes from the per-run
# `*.pin`, and pinsource.sbatch showed that file misses 18.2 % of what a run goes on to accept,
# because cross-run transfer writes into the merged `study.*.pin` afterwards. The 52.2 % nomination
# hole this script reported is therefore overstated. Use rejsplit.sbatch.
# Where does CI-diapasef lose? This set has the widest gap in the benchmark, andes at 37.6 % of
# DIA-NN, and it has never had the study that D8a got. For the precursors DIA-NN reports, this
# counts how many andes never writes a row for at any q (a nomination loss) and how many it writes a
# row for and then rejects (a ranking loss). Both arms of the keep rule are read, so the flag's
# effect on each class is visible.
set -uo pipefail
O=/nfs/research/juan/singj/pr654/r96/eval/dpoverlap2; mkdir -p $O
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
dn_set = {(strip_mods(str(p)), str(z)) for p, z in zip(dn[pc], dn[zc])}
print(f"DIA-NN precursors at 1 % q, pooled over runs, by stripped sequence and charge: {len(dn_set):,}\n")

def andes_sets(d):
    """written: any target PIN row. accepted: q <= 1 % in the rescored tables."""
    written = set(); accepted = set()
    for p in glob.glob(os.path.join(d, "*.pin")):
        if os.path.basename(p).startswith("study."): continue
        with open(p) as f:
            h = f.readline().rstrip("\n").split("\t")
            i_lab, i_pep = h.index("Label"), h.index("Peptide")
            zs = [(h.index(f"charge{z}"), str(z)) for z in (2, 3, 4) if f"charge{z}" in h]
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) <= i_pep or c[i_lab] != "1": continue
                z = next((zz for i, zz in zs if c[i] == "1"), "")
                written.add((strip_mods(c[i_pep]), z))
    for p in glob.glob(os.path.join(d, "study.*.percolator.target.psms.txt")):
        with open(p) as f:
            h = f.readline().rstrip("\n").split("\t")
            i_q, i_pep, i_ch = h.index("q-value"), h.index("peptide"), h.index("charge")
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) <= max(i_q, i_pep, i_ch): continue
                try:
                    if float(c[i_q]) <= 0.01: accepted.add((strip_mods(c[i_pep]), c[i_ch]))
                except ValueError:
                    pass
    return written, accepted

print("| Arm | DIA-NN precursors andes accepts | writes a row but rejects | never writes a row |")
print("|---|---|---|---|")
for label, arm in [("depth 300", "retr-ms1-k300"), ("depth 300 plus keep", "pkeep-ms1-q1-k300")]:
    d = f"{R}/{arm}/CI-diapasef"
    if not os.path.isdir(d):
        print(f"| {label} | arm missing | | |"); continue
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
EOF
echo "report written"
