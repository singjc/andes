#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=128G
#SBATCH -t 06:00:00
# Is the quarter that loses badly the same population on SCIEX as on diaPASEF, or only the same size?
#
# sxsplit put the PXD002952 shape at 44.0 % accepted, 6.0 % near the cut, 24.3 % far from it and
# 25.7 % never scored. The far share matches CI-diapasef's 24.3 against about 25 %, and the near share
# matches at about 6 %, across two vendors with different windows, slice counts and retrieval depths.
# That coincidence is the reason for this job. Equal size is not equal cause.
#
# This repeats the rejfeat contrast on SCIEX: the merged-PIN features of the rows andes accepts
# against the rows it leaves beyond q = 0.1, DIA-NN sequences only, so the groups differ in outcome
# and not in what DIA-NN found. On CI-diapasef the ranking was peak competition first (p2_lone_gap,
# 0.92 pooled sd), top-six ion coverage second (p2_any6, 0.79), peptide length third (0.71), with the
# gate features fourth and fifth.
#
# The merged study PIN is read, not the per-run one: pinsource showed the per-run file misses 18.2 %
# of what a run accepts, which is the fault that invalidated the earlier nomination figures.
#
# Prediction, written before the numbers. If this is one problem, the same three features should lead
# in the same order. I expect that, with one difference: a TripleTOF has no ion mobility to separate
# co-eluting precursors, so peak competition should separate at least as strongly here, not less. If
# instead the gate features lead on SCIEX while fragment competition led on diaPASEF, then the equal
# size is a coincidence and the two vendors need different work. Note the limit before the numbers
# land: this arm is default depth and one slice, so the two sets differ in configuration as well as
# vendor, and a difference in the ranking cannot be pinned on the vendor alone.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/sxfeat; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import glob, os
import pandas as pd

R = "/nfs/research/juan/singj/pr654/r96"
W = "/nfs/research/juan/singj/pr654/r96"
DN = f"{R}/diann/PXD002952/report.parquet"
if not os.path.exists(DN):
    DN = f"{R}/diann/PXD002952/report-first-pass.parquet"
ARM = "andes"
D = f"{R}/{ARM}/PXD002952"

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
print("# PXD002952: which feature fails on the rows that lose badly\n")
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
