#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=128G
#SBATCH -t 06:00:00
# Does peptide length still separate the accepted rows from the rows beyond q = 0.1 once the number
# of matched ions is held fixed?
#
# rejfeat found the far group's median peptide is 13 residues against 16 for the accepted group, a
# 0.71 sd gap, third behind two fragment-evidence features. Length and ion count are mechanically
# linked, because a short peptide has fewer fragments to match at all, so that gap could be nothing
# but the ion count in disguise. This separates the two. Within each bucket of matched ions, it asks
# what share of rows are accepted at each length, and what the score features read.
#
# The answers point in different directions and both are actionable. If the length trend disappears
# at a fixed ion count, length acts only through the count, and the fix is to normalise the score by
# how many fragments the peptide could produce. If the trend survives, short peptides lose for some
# other reason and normalising the count would not help.
#
# Prediction, written before the numbers. I expect the trend to largely collapse. `p2_gap` and
# `p2_lone_gap`, the two strongest separators in rejfeat, are sums of per-ion terms, so they grow
# with the number of ions and therefore with length; holding the count fixed should remove most of
# the apparent length effect. If a clear trend still remains at matched count I will have been wrong
# about the mechanism twice in a row on this question.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/rejlen; mkdir -p $O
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
print("# CI-diapasef: is the length gap anything more than the ion count?\n")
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

KEEP = ["pep_len", "p2_nall", "p2_gap", "p2_lone_gap", "p2_any6", "p2_cos_sum"]
recs = []
with open(pin) as f:
    h = f.readline().rstrip("\n").split("\t")
    i_lab, i_pep = h.index("Label"), h.index("Peptide")
    have = [c for c in KEEP if c in h]
    idx = {c: h.index(c) for c in have}
    for line in f:
        c = line.rstrip("\n").split("\t")
        if len(c) <= i_pep or c[i_lab] != "1":
            continue
        k = strip_mods(c[i_pep])
        g = 1 if k in near else (0 if k in far else None)
        if g is None:
            continue
        try:
            r = [float(c[idx[x]]) for x in have]
        except (ValueError, IndexError):
            continue
        recs.append(r + [g])

df = pd.DataFrame(recs, columns=have + ["accepted"])
print(f"Rows read: {len(df):,} ({int(df.accepted.sum()):,} accepted, {int((1-df.accepted).sum()):,} far).\n")
if "pep_len" not in df or "p2_nall" not in df or df.empty:
    print("missing pep_len or p2_nall")
    raise SystemExit

lb = [0, 9, 12, 15, 19, 99]
ll = ["<=9", "10-12", "13-15", "16-19", "20+"]
df["lenb"] = pd.cut(df.pep_len, bins=lb, labels=ll)
nb = sorted(x for x in df.p2_nall.unique() if x == x)
df["nallb"] = pd.cut(df.p2_nall, bins=[-1, 3, 5, 7, 9, 999],
                     labels=["<=3", "4-5", "6-7", "8-9", "10+"])

print("## Accepted share by length, ignoring the ion count\n")
print("| length | rows | accepted share |")
print("|---|---|---|")
for l in ll:
    s = df[df.lenb == l]
    if len(s):
        print(f"| {l} | {len(s):,} | {s.accepted.mean()*100:.1f} % |")
print()

print("## Accepted share by length, within each matched-ion bucket\n")
print("A trend down the rows of one column is a length effect that the ion count does not explain.\n")
hdr = "| matched ions | " + " | ".join(ll) + " |"
print(hdr)
print("|" + "---|" * (len(ll) + 1))
for n in ["<=3", "4-5", "6-7", "8-9", "10+"]:
    s = df[df.nallb == n]
    cells = []
    for l in ll:
        t = s[s.lenb == l]
        cells.append(f"{t.accepted.mean()*100:.1f} % ({len(t):,})" if len(t) >= 50 else "-")
    print(f"| {n} | " + " | ".join(cells) + " |")
print()

for feat in ["p2_gap", "p2_lone_gap", "p2_cos_sum"]:
    if feat not in df:
        continue
    print(f"## Median `{feat}` by length within each matched-ion bucket\n")
    print(hdr)
    print("|" + "---|" * (len(ll) + 1))
    for n in ["<=3", "4-5", "6-7", "8-9", "10+"]:
        s = df[df.nallb == n]
        cells = []
        for l in ll:
            t = s[s.lenb == l]
            cells.append(f"{t[feat].median():.3g}" if len(t) >= 50 else "-")
        print(f"| {n} | " + " | ".join(cells) + " |")
    print()

print("Read the second table first. If each column holds roughly one value down its rows, the ion")
print("count carries the length effect and the score should be normalised by the fragments a peptide")
print("could produce. If the share still falls towards the short end inside a single ion bucket, the")
print("count is not the whole story.\n")
EOF
echo "report written"
