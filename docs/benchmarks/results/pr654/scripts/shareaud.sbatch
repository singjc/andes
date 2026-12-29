#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=128G
#SBATCH -t 06:00:00
# Does the peak-competition penalty catch wrong answers, or only punish real precursors for having a
# neighbour?
#
# rejfeat ranked `p2_lone_gap` first among the features that separate the rows andes accepts from the
# rows it leaves beyond q = 0.1 on DIA-NN's own sequences, at 0.92 pooled sd, with `p2_shared` sixth.
# Both measure the same thing: the evidence a row loses to another row that claims the same peaks more
# strongly. A feature that large deserves a check of what it is for. A real precursor that co-elutes
# with a stronger neighbour is penalised by it, and so is a wrong answer that borrows another
# precursor's peaks, and from the PIN alone those look the same.
#
# The decoys settle it. If the penalty separates targets from decoys about as strongly as it separates
# accepted from far targets, it is doing the job it exists for. If it barely separates targets from
# decoys while separating accepted from far targets at 0.92, then most of its effect falls on real
# precursors that share peaks with a true neighbour, and the penalty is the fault rather than the
# evidence.
#
# Prediction, written before the numbers. I expect the target-to-decoy separation to be clearly
# weaker than 0.92 but not absent, somewhere around 0.3 to 0.5, because a decoy sequence can still
# collide with a real precursor's peaks. If it comes out near zero, the penalty is close to pure
# collateral damage on co-eluting precursors. If it comes out near 0.9 I am wrong and the feature is
# doing exactly what it should.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/shareaud; mkdir -p $O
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
FEATS = ["p2_lone_gap", "p2_shared", "p2_any6", "pep_len", "p2_llr", "p2_gap"]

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
print("# CI-diapasef: what the peak-competition penalty actually separates\n")
print(f"Arm `{ARM}`. DIA-NN sequences at 1 % q: {len(dn_set):,}\n")

best = {}
for p in sorted(glob.glob(os.path.join(D, "study.*.percolator.target.psms.txt"))):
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
near = {k for k, q in best.items() if q <= 0.01}
far = {k for k, q in best.items() if q > 0.1}
print(f"Accepted: {len(near):,}. Beyond q = 0.1: {len(far):,}.\n")

pins = sorted(glob.glob(os.path.join(D, "study.*.pin")))
if not pins:
    print("no merged PIN")
    raise SystemExit
pin = pins[0]
print(f"Features from `{os.path.basename(pin)}`.\n")

groups = {"accepted": [], "far": [], "target": [], "decoy": []}
with open(pin) as f:
    h = f.readline().rstrip("\n").split("\t")
    i_lab, i_pep = h.index("Label"), h.index("Peptide")
    have = [c for c in FEATS if c in h]
    idx = {c: h.index(c) for c in have}
    for line in f:
        c = line.rstrip("\n").split("\t")
        if len(c) <= i_pep:
            continue
        try:
            r = [float(c[idx[x]]) for x in have]
        except (ValueError, IndexError):
            continue
        if c[i_lab] == "1":
            groups["target"].append(r)
            k = strip_mods(c[i_pep])
            if k in near:
                groups["accepted"].append(r)
            elif k in far:
                groups["far"].append(r)
        else:
            groups["decoy"].append(r)

g = {k: pd.DataFrame(v, columns=have) for k, v in groups.items()}
for k, v in g.items():
    print(f"- {k}: {len(v):,} rows")
print()

def sep(a, b, c):
    """Standardised difference of medians, on the pooled spread of both groups."""
    sd = pd.concat([a[c], b[c]]).std()
    if not sd or sd != sd or sd <= 0:
        return float("nan")
    return abs(a[c].median() - b[c].median()) / sd

print("## The same feature, measured against two contrasts\n")
print("| feature | accepted vs far (sd) | target vs decoy (sd) | ratio |")
print("|---|---|---|---|")
for c in have:
    s1 = sep(g["accepted"], g["far"], c)
    s2 = sep(g["target"], g["decoy"], c)
    rat = f"{s1/s2:.1f}x" if s2 and s2 == s2 and s2 > 0 else "-"
    print(f"| `{c}` | **{s1:.2f}** | {s2:.2f} | {rat} |")
print()

print("## How often a row loses any evidence to a competitor\n")
print("| group | share with `p2_lone_gap` below zero | median when it is below zero |")
print("|---|---|---|")
for k in ["accepted", "far", "target", "decoy"]:
    v = g[k]
    if "p2_lone_gap" not in v or v.empty:
        continue
    lost = v[v.p2_lone_gap < 0]
    med = f"{lost.p2_lone_gap.median():.3g}" if len(lost) else "-"
    print(f"| {k} | {len(lost)/len(v)*100:.1f} % | {med} |")
print()

print("A ratio well above one means the feature pushes accepted and far targets apart much harder")
print("than it pushes targets and decoys apart, so most of its effect lands on real precursors that")
print("share peaks with a true neighbour rather than on wrong answers.\n")
EOF
echo "report written"
