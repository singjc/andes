#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=128G
#SBATCH -t 06:00:00
# Which feature fails on the quarter of DIA-NN's sequences that andes scores but leaves far from the
# cut? rejsplit put the shape of the CI-diapasef gap at 64.5 % accepted, 4.9 % never scored, about
# 5 % within reach of better ranking, and about 25 % with a row beyond q = 0.1. That last quarter is
# the target, and nothing measured so far moves it. This compares the PIN features of the rows andes
# accepts against the rows it leaves beyond q = 0.1, for DIA-NN sequences only, so the two groups
# differ in outcome and not in whether DIA-NN found them.
#
# The merged study PIN is read, not the per-run one: pinsource showed the per-run file misses 18.2 %
# of what a run accepts, which is the fault that invalidated the earlier nomination figures.
#
# Prediction, written before the numbers. If the far group is mostly wrong-scan rows, its retention
# time and mobility errors should be the features that separate, since a row at the wrong elution
# point can still match ions by chance. If instead the fragment evidence separates and the errors do
# not, then andes is looking at the right place and simply scoring the evidence worse than DIA-NN,
# which would be a harder and more interesting problem. My expectation is the first: the gate
# features separate, the ion counts separate less.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/rejfeat; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import glob, os
import pandas as pd

R = "/nfs/research/juan/singj/pr654/r96"
W = "/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/r96"
DN = f"{W}/diann/CI-diapasef/report.parquet"
if not os.path.exists(DN):
    DN = f"{W}/diann/CI-diapasef/report-first-pass.parquet"
ARM = "retr-ms4-k300"
D = f"{R}/{ARM}/CI-diapasef"

def strip_mods(seq):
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
print("# CI-diapasef: which feature fails on the rows that lose badly\n")
print(f"Arm `{ARM}`. DIA-NN sequences at 1 % q: {len(dn_set):,}\n")

# The best q each DIA-NN sequence reaches, and the run it reached it in, so the right PIN is read.
best = {}
for p in sorted(glob.glob(os.path.join(D, "study.*.percolator.target.psms.txt"))):
    run = os.path.basename(p)[len("study."):-len(".percolator.target.psms.txt")]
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
            if k in dn_set and (k not in best or q < best[k][0]):
                best[k] = (q, run)

near = {k for k, (q, _) in best.items() if q <= 0.01}
far = {k for k, (q, _) in best.items() if q > 0.1}
print(f"Accepted: {len(near):,}. Beyond q = 0.1: {len(far):,}.\n")

# One run's merged PIN carries the features. Each group's rows are taken from the same file, so no
# per-run difference can separate them.
pins = sorted(glob.glob(os.path.join(D, "study.*.pin")))
if not pins:
    print("no merged PIN")
    raise SystemExit
pin = pins[0]
print(f"Features from `{os.path.basename(pin)}`, the merged PIN that is actually rescored.\n")

rows = {"accepted": [], "far": []}
with open(pin) as f:
    h = f.readline().rstrip("\n").split("\t")
    i_lab, i_pep = h.index("Label"), h.index("Peptide")
    feats = [c for c in h if c not in
             ("SpecId", "Label", "ScanNr", "Peptide", "Proteins", "FileName", "filename")]
    idx = {c: h.index(c) for c in feats}
    for line in f:
        c = line.rstrip("\n").split("\t")
        if len(c) <= i_pep or c[i_lab] != "1":
            continue
        k = strip_mods(c[i_pep])
        g = "accepted" if k in near else ("far" if k in far else None)
        if g is None:
            continue
        try:
            rows[g].append([float(c[idx[x]]) for x in feats])
        except (ValueError, IndexError):
            continue

a = pd.DataFrame(rows["accepted"], columns=feats)
b = pd.DataFrame(rows["far"], columns=feats)
print(f"Rows read: {len(a):,} accepted, {len(b):,} far.\n")
if len(a) and len(b):
    # Standardised difference of medians, so features on different scales can be ranked together.
    out = []
    for c in feats:
        ma, mb = a[c].median(), b[c].median()
        sd = pd.concat([a[c], b[c]]).std()
        if sd and sd == sd and sd > 0:
            out.append((abs(ma - mb) / sd, c, ma, mb))
    out.sort(reverse=True)
    print("| feature | accepted median | far median | difference in pooled sd |")
    print("|---|---|---|---|")
    for d, c, ma, mb in out[:18]:
        print(f"| `{c}` | {ma:.4g} | {mb:.4g} | **{d:.2f}** |")
    print()
    print("A large difference means the feature already separates the two groups, so the rescorer has")
    print("the signal and is not using it. A small difference on the gate features (retention time,")
    print("mobility) with a large one on the fragment features would mean the rows are in the right")
    print("place and simply match less evidence, which is the harder case.\n")
EOF
echo "report written"
