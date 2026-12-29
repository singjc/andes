#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=192G
#SBATCH -t 06:00:00
# Repair of shareaud, whose target-to-decoy column is an artefact of my own statistic.
#
# shareaud compared the median of every target row against the median of every decoy row and got 0.00
# for all six features, including `p2_llr`, which is the main discriminant and cannot possibly carry
# no information. The fault is the statistic, not the features. One run's PIN holds 7.9 M target rows
# against 50 k accepted sequences, so the overwhelming majority of target rows are wrong assignments
# and both medians sit in the same junk regime. A median cannot see a difference that lives in the
# tail.
#
# This replaces it with the area under the ROC curve, which uses the whole distribution and is scale
# free, computed by rank sum on a random subsample of each group so the memory stays bounded. It also
# reports the high quantiles, since the question is about the tail where the accepted rows live.
#
# Prediction, written before the numbers. `p2_llr` and `p2_gap` should come out clearly above 0.5,
# somewhere in 0.6 to 0.8, because they are what the rescorer mainly runs on. `p2_lone_gap` should
# come out near 0.5: shareaud already showed the share of rows that lose evidence to a competitor is
# 51.5 % of targets against 51.7 % of decoys, which is the same number. If that holds, the competition
# penalty carries almost no target-to-decoy information, so the rescorer can give it little weight,
# and it is a symptom of a row that lost its peaks rather than the cause of its rejection.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/shareauc; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import glob, os, random
import pandas as pd

R = "/nfs/research/juan/singj/pr654/r96"
ARM = "retr-ms4-k300"
D = f"{R}/{ARM}/CI-diapasef"
FEATS = ["p2_lone_gap", "p2_shared", "p2_lone", "p2_any6", "pep_len", "p2_llr", "p2_gap",
         "p2_cos_sum", "p2_rterr", "xr_max"]
CAP = 600_000          # rows kept per group, by reservoir, so memory stays bounded
random.seed(11)

pins = sorted(glob.glob(os.path.join(D, "study.*.pin")))
if not pins:
    print("no merged PIN")
    raise SystemExit
pin = pins[0]
print("# CI-diapasef: do these features separate targets from decoys at all?\n")
print(f"From `{os.path.basename(pin)}`, arm `{ARM}`.\n")
print("shareaud's median contrast read 0.00 for every feature, including `p2_llr`. That is a fault")
print("in the statistic: most target rows in a PIN are wrong assignments, so both medians sit in the")
print("same junk regime. The area under the ROC curve below uses the whole distribution instead.\n")

keep = {"target": [], "decoy": []}
seen = {"target": 0, "decoy": 0}
with open(pin) as f:
    h = f.readline().rstrip("\n").split("\t")
    i_lab = h.index("Label")
    have = [c for c in FEATS if c in h]
    idx = {c: h.index(c) for c in have}
    for line in f:
        c = line.rstrip("\n").split("\t")
        if len(c) <= i_lab:
            continue
        g = "target" if c[i_lab] == "1" else "decoy"
        seen[g] += 1
        try:
            r = [float(c[idx[x]]) for x in have]
        except (ValueError, IndexError):
            continue
        if len(keep[g]) < CAP:
            keep[g].append(r)
        else:
            j = random.randrange(seen[g])
            if j < CAP:
                keep[g][j] = r

t = pd.DataFrame(keep["target"], columns=have)
d = pd.DataFrame(keep["decoy"], columns=have)
print(f"Rows seen: {seen['target']:,} target, {seen['decoy']:,} decoy. "
      f"Sampled: {len(t):,} and {len(d):,}.\n")

def auc(a, b):
    """P(a > b) + half the ties, from the rank sum of the pooled values."""
    both = pd.concat([a, b], ignore_index=True)
    r = both.rank(method="average")
    n1, n2 = len(a), len(b)
    return (r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n2)

print("## Area under the ROC curve, target against decoy\n")
print("0.5 means the feature tells the rescorer nothing about which rows are right.\n")
print("| feature | AUC | target 90th pct | decoy 90th pct | target 99th pct | decoy 99th pct |")
print("|---|---|---|---|---|---|")
rows = []
for c in have:
    a = auc(t[c].dropna(), d[c].dropna())
    rows.append((abs(a - 0.5), a, c))
rows.sort(reverse=True)
for _, a, c in rows:
    print(f"| `{c}` | **{a:.3f}** | {t[c].quantile(0.9):.4g} | {d[c].quantile(0.9):.4g} "
          f"| {t[c].quantile(0.99):.4g} | {d[c].quantile(0.99):.4g} |")
print()
print("Compare each AUC with the same feature's accepted-against-far separation in shareaud. A")
print("feature that splits accepted from far targets strongly while sitting at 0.5 here cannot be")
print("what pushes those rows below the cut, because the rescorer has no reason to weight it.\n")
EOF
echo "report written"
