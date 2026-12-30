#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=192G
#SBATCH -t 04:00:00
# D6 by load: are the borrowed rows safe because they are borrowed from stronger runs?
#
# `xfervote.sbatch` (job 63259628) found that on D6 the accepted rows that came from cross-run
# transfer carry **less** entrapment than the rows a run found for itself, 0.464 % against 0.582 %, a
# ratio of 0.80x. On SCIEX and CI-diapasef the ratio ran the other way, 1.84x and 2.90x. I wrote an
# explanation beside that result: where transfer does routine work it is reliable, and where it is a
# last resort it is not.
#
# That explanation is a guess and it has not been tested. D6 is the one set that can test it, because
# its four runs are a load series: 0.75, 1.5, 3 and 15 ng of the same sample. If borrowing from a
# stronger run is what makes a transferred row safe, the effect must depend on the load of the run
# that receives it.
#
# Prediction, written before the numbers.
#   1. The transferred share of accepted rows falls as the load rises. The 0.75 ng run has the least
#      evidence of its own, so it should borrow most, and the 15 ng run should borrow least.
#   2. The transferred rows should be at least as accurate as the found rows in the low-load runs,
#      which is where the 0.80x comes from, and the advantage should shrink or reverse at 15 ng.
# If instead the ratio sits below 1 at every load, the explanation is wrong and the safety of these
# rows has nothing to do with borrowing from a stronger neighbour.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/xferfdp; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/d6load.md 2>&1
import glob, os, re

D = "/nfs/research/juan/singj/pr654/r96/vnorm-ms8-v0/D6"
ALPHA = 0.01
# Load in ng is in the file name: DIA_075, DIA_1_5, DIA_3, DIA_15.
LOAD = {"075": 0.75, "1_5": 1.5, "3": 3.0, "15": 15.0}

print("# D6 by load: where do the safe borrowed rows come from?\n")
print("One arm, `vnorm-ms8-v0`, four runs of the same sample at four loads. Entrapment is the")
print(f"grader's `_p_target` rule and the share is N_E/N over rows accepted at q <= {ALPHA}.\n")

rows = []
for pin in sorted(glob.glob(os.path.join(D, "study.*.pin"))):
    m = re.search(r"_DIA_(075|1_5|15|3)_", os.path.basename(pin))
    if not m:
        print(f"- cannot read a load from `{os.path.basename(pin)}`")
        continue
    load = LOAD[m.group(1)]
    psm = pin[:-len(".pin")] + ".percolator.target.psms.txt"
    if not os.path.exists(psm):
        print(f"- no target table for `{os.path.basename(pin)}`")
        continue

    q = {}
    with open(psm) as f:
        h = f.readline().rstrip("\n").split("\t")
        i_q = h.index("q-value")
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) > i_q:
                try:
                    q[c[0]] = float(c[i_q])
                except ValueError:
                    pass

    g = {0: [0, 0], 1: [0, 0]}
    seen = matched = 0
    with open(pin) as f:
        h = f.readline().rstrip("\n").split("\t")
        i_id, i_lab, i_x = h.index("SpecId"), h.index("Label"), h.index("xfer")
        i_pro = h.index("Proteins")
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= i_pro or c[i_lab] != "1":
                continue
            seen += 1
            qq = q.get(c[i_id])
            if qq is None:
                continue
            matched += 1
            if qq > ALPHA:
                continue
            try:
                x = 1 if float(c[i_x]) > 0.5 else 0
            except ValueError:
                continue
            prots = [p for p in c[i_pro:] if p]
            g[x][0] += 1
            g[x][1] += 1 if (prots and all(p.endswith("_p_target") for p in prots)) else 0
    rows.append((load, g, matched / seen * 100 if seen else 0.0))

rows.sort()
print("| load, ng | accepted | transferred | transferred share | entrapment, found | entrapment, transferred | ratio |")
print("|---|---|---|---|---|---|---|")
for load, g, cov in rows:
    n0, e0 = g[0]
    n1, e1 = g[1]
    n = n0 + n1
    if not n or not n0 or not n1:
        print(f"| {load} | {n:,} | {n1:,} | - | - | - | - |")
        continue
    r0, r1 = e0 / n0, e1 / n1
    ratio = f"**{r1 / r0:.2f}x**" if r0 else "-"
    print(f"| {load} | {n:,} | {n1:,} | **{n1/n*100:.1f} %** | {r0*100:.3f} % | {r1*100:.3f} % | {ratio} |")

print()
for load, g, cov in rows:
    print(f"- {load} ng join coverage {cov:.1f} %.")
print()
print("Read the transferred share down the table against the load. If it falls as the load rises, the")
print("runs with least material borrow most. Read the ratio column for whether those borrowed rows are")
print("the safe ones. A ratio below 1 at every load would refute the explanation this tests.\n")
EOF
echo done
