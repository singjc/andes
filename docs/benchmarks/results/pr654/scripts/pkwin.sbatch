#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=128G
#SBATCH -t 04:00:00
# Who wins the peaks that the far rows lose?
#
# `rejfeat` and `sxfeat` named `p2_lone_gap` as the strongest separator of the diaPASEF rows that
# andes scores and then ranks far from the cut, at 0.92 pooled standard deviations. That feature says
# a row lost a peak competition. It does not say what beat it, and the identity decides whether a fix
# exists:
#
#   a decoy winner, or a target winner that scores barely better -> the ranking is wrong, a fix exists
#   a target winner that scores clearly better                   -> honest ambiguity, no flag helps
#
# Branch `exp/dia-peak-winner` (7d90c52d) adds the two columns this needs, out of data `share_peaks`
# already held: `p2_lose_decoy`, the share of a row's lost peaks taken by a decoy row, and
# `p2_lose_margin`, the mean amount by which the winner outscores this row. This script reads them on
# the arm built from that branch, the same way sxfeat read the other features.
#
# The arm is D8a and not CI-diapasef, which is where the quarter was quantified. D8a holds one run, so
# the arm costs about a sixth of the time, and the winner question is answered inside one run. The cost
# is that the share of far rows on D8a is not measured, so this says what beats the far rows and not
# how many of them there are.
#
# Two new columns enter the feature vector, so the rescorer fits a different model than any arm in the
# pull request tables. **No count from this arm belongs in those tables.** The comparison here is
# between groups of rows inside this one arm, which that caveat does not touch.
#
# Prediction, written before the run. `p2_lose_decoy` on the far rows sits near the decoy share of the
# pool and not above it, because a decoy that outscores a real precursor on its own peaks should be
# rare at this error rate. `p2_lose_margin` on the far rows is small, under about 2 points, which would
# say the winners are barely better and the loss is close to a coin toss. That pair is the
# ranking-fault case and it has a fix: a row beaten by a marginal claimant should not forfeit its whole
# log term. The failure mode that matters: a large margin on the far rows means the winners are clearly
# better, the quarter is honest ambiguity, and the record should say to stop spending flags on it.
set -uo pipefail
R=${R96_ROOT:-/nfs/research/juan/singj/pr654/r96}
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/pkwin; mkdir -p $O
ARM=${ARM:-pkwin-ms8-q0}
DS=${DS:-D8a}
# One report for each dataset. The first CI-diapasef submission passed OUT and this script ignored it,
# so it would have overwritten the D8a report with the CI-diapasef one.
OUT=${OUT:-report}
export ARM DS R
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/$OUT.md 2>&1
import glob, os
import pandas as pd

R = os.environ["R"]
ARM = os.environ["ARM"]
DS = os.environ["DS"]
D = f"{R}/{ARM}/{DS}"
W = "/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/r96"
DN = f"{W}/diann/{DS}/report.parquet"
if not os.path.exists(DN):
    DN = f"{W}/diann/{DS}/report-first-pass.parquet"
if not os.path.exists(DN):
    DN = f"{R}/diann/{DS}/report.parquet"
if not os.path.exists(DN):
    raise SystemExit(f"no DIA-NN reference for {DS}, refusing to report a split with no reference")
if not os.path.isdir(D):
    raise SystemExit(f"no arm directory {D}")

def strip_mods(seq):
    # Percolator writes the peptide with its flanking residues, as in K.PEPTIDE.P. Keeping those two
    # letters is what made the first run of this script match 30 sequences out of 92,784: every
    # peptide became a different string from the DIA-NN one. sxsplit2.sbatch strips them, and this
    # copy had dropped that line.
    s = str(seq)
    if len(s) > 4 and s[1] == '.' and s[-2] == '.':
        s = s[2:-2]
    out, depth = [], 0
    for ch in s:
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth = max(0, depth - 1)
        elif depth == 0 and ch.isalpha():
            out.append(ch)
    return ''.join(out)

print(f"# {DS}: who wins the peaks the far rows lose\n")
print(f"Arm `{ARM}`, built from `exp/dia-peak-winner`. DIA-NN report: `{os.path.basename(DN)}`.\n")
print("Two new columns change the feature vector, so no count here is comparable with a pull request")
print("table. The comparison is between groups of rows inside this one arm.\n")

dn = pd.read_parquet(DN)
qc = "Q.Value" if "Q.Value" in dn.columns else "QValue"
pc = "Stripped.Sequence" if "Stripped.Sequence" in dn.columns else "Precursor.Id"
dn_set = {strip_mods(p) for p in dn[dn[qc] <= 0.01][pc]}
print(f"DIA-NN sequences at 1 % q: {len(dn_set):,}\n")

best = {}
for p in sorted(glob.glob(os.path.join(D, "study.*.percolator.target.psms.txt"))):
    t = pd.read_csv(p, sep="\t", usecols=lambda c: c in ("PSMId", "q-value", "peptide"))
    qn = "q-value" if "q-value" in t.columns else t.columns[1]
    for pep, q in zip(t["peptide"], t[qn]):
        k = strip_mods(pep)
        if k in dn_set and (k not in best or q < best[k]):
            best[k] = q
near = {k for k, q in best.items() if q <= 0.01}
far = {k for k, q in best.items() if q > 0.1}
print(f"Accepted at 1 % q: {len(near):,}. Scored and beyond q = 0.1: {len(far):,}.\n")

pins = sorted(glob.glob(os.path.join(D, "study.*.pin")))
if not pins:
    pins = sorted(glob.glob(os.path.join(D, "*.pin")))
if not pins:
    raise SystemExit("no PIN found")
pin = pins[0]
print(f"Features from `{os.path.basename(pin)}`.\n")

rows = {"accepted": [], "far": []}
n_decoy = n_target = 0
with open(pin) as f:
    h = f.readline().rstrip("\n").split("\t")
    i_lab, i_pep = h.index("Label"), h.index("Peptide")
    feats = [c for c in h if c not in
             ("SpecId", "Label", "ScanNr", "Peptide", "Proteins", "FileName", "filename")]
    idx = {c: h.index(c) for c in feats}
    for line in f:
        c = line.rstrip("\n").split("\t")
        if len(c) <= i_pep:
            continue
        if c[i_lab] == "1":
            n_target += 1
        else:
            n_decoy += 1
            continue
        k = strip_mods(c[i_pep])
        g = "accepted" if k in near else ("far" if k in far else None)
        if g is None:
            continue
        try:
            rows[g].append([float(c[idx[x]]) for x in feats])
        except (ValueError, IndexError):
            continue

share = n_decoy / max(1, n_decoy + n_target)
print(f"Decoy share of the PIN: {share:.3f} ({n_decoy:,} decoy rows, {n_target:,} target rows). That is")
print("the number `p2_lose_decoy` must be read against: a value near it means decoys win peaks at the")
print("rate their presence predicts, and a value above it means they win more than their share.\n")

a = pd.DataFrame(rows["accepted"], columns=feats)
b = pd.DataFrame(rows["far"], columns=feats)
print(f"Rows read: {len(a):,} accepted, {len(b):,} far.\n")
if len(a) < 500 or len(b) < 500:
    raise SystemExit(f"too few rows matched ({len(a)} accepted, {len(b)} far) for a median to mean "
                     f"anything on a set with {len(dn_set):,} DIA-NN sequences. The join is broken, "
                     f"and a table from these rows would be noise.")

print("## The two new columns\n")
print("| column | accepted median | far median | far quartiles | difference in pooled sd |")
print("|---|---|---|---|---|")
for c in ("p2_lose_decoy", "p2_lose_margin", "p2_lone_gap", "p2_shared"):
    if c not in feats:
        print(f"| `{c}` | absent from this PIN | | | |")
        continue
    ma, mb = a[c].median(), b[c].median()
    sd = pd.concat([a[c], b[c]]).std()
    d = abs(ma - mb) / sd if sd and sd == sd and sd > 0 else float("nan")
    q1, q3 = b[c].quantile(0.25), b[c].quantile(0.75)
    print(f"| `{c}` | {ma:.4g} | {mb:.4g} | {q1:.4g} to {q3:.4g} | **{d:.2f}** |")
print()

# The margin matters most where a row actually lost something, so report it on that subset too.
if "p2_lose_margin" in feats and "p2_shared" in feats:
    lost_b = b[b["p2_shared"] > 0]
    lost_a = a[a["p2_shared"] > 0]
    print("## Rows that lost at least one peak\n")
    print(f"Far rows that lost a peak: {len(lost_b):,} of {len(b):,}. Accepted rows that lost a peak: "
          f"{len(lost_a):,} of {len(a):,}.\n")
    if len(lost_b):
        print("| group | lose_margin median | lose_margin 90th pct | lose_decoy median |")
        print("|---|---|---|---|")
        for name, g in (("accepted", lost_a), ("far", lost_b)):
            if len(g):
                print(f"| {name} | {g['p2_lose_margin'].median():.4g} | "
                      f"{g['p2_lose_margin'].quantile(0.9):.4g} | {g['p2_lose_decoy'].median():.4g} |")
        print()

print("## Every feature, ranked\n")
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
EOF
