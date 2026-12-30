#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=192G
#SBATCH -t 06:00:00
# Does the retrieval-depth flag push accepted rows toward cross-run transfer, and does that cost?
#
# `xferfdp.sbatch` (job 63252399) found that accepted transferred rows carry more entrapment than the
# rows a run finds for itself: 1.84 times on SCIEX, 2.90 times on CI-diapasef. The global FDP was
# still near 0.5 %, half of nominal, so nothing is broken. The asymmetry still predicts something
# testable: any change that moves the accepted mix toward transfer should drag FDP upward.
#
# The retrieval-depth flag is that change. Its fitted weights lift the cross-run block from 2-4 % of
# the rescorer's weight to 12-27 %. So this reads the same split on a matched pair, the same
# CI-diapasef run with the flag off and with depth 300, and asks whether the transferred share of
# accepted rows grows.
#
# Prediction, written before the numbers. The transferred share of accepted rows rises with depth,
# because deeper retrieval gives the cross-run step more candidates to transfer onto, and the
# entrapment share of the transferred group stays about where it is. If instead the transferred share
# is flat, the depth gain is coming from rows each run finds for itself, and the weight shift means
# the rescorer re-ranks with cross-run evidence rather than harvesting more of it. That second result
# would be the better news and I think it is less likely.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/xferfdp; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/depth.md 2>&1
import glob, os

R = "/nfs/research/juan/singj/pr654/r96"
SETS = [("CI-diapasef, flag off", f"{R}/andes/CI-diapasef"),
        ("CI-diapasef, depth 300", f"{R}/retr-ms4-k300/CI-diapasef")]
ALPHA = 0.01
RUN = "Alpha_01"

print("# Does retrieval depth buy its rows from cross-run transfer?\n")
print("One matched pair, the same CI-diapasef run, flag off against depth 300. Entrapment is the")
print(f"grader's `_p_target` rule and the share is N_E/N over rows accepted at q <= {ALPHA}.\n")

rows = []
for name, d in SETS:
    pins = [p for p in sorted(glob.glob(os.path.join(d, "study.*.pin"))) if RUN in p]
    if not pins:
        print(f"`{name}`: no merged PIN for {RUN}\n")
        continue
    pin = pins[0]
    psm = pin[:-len(".pin")] + ".percolator.target.psms.txt"
    if not os.path.exists(psm):
        print(f"`{name}`: no target table\n")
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
    rows.append((name, g, matched / seen * 100 if seen else 0.0))

print("| arm | accepted | transferred | transferred share | entrapment, found | entrapment, transferred | overall FDP |")
print("|---|---|---|---|---|---|---|")
for name, g, cov in rows:
    n0, e0 = g[0]
    n1, e1 = g[1]
    n = n0 + n1
    if not n:
        continue
    print(f"| {name} | {n:,} | {n1:,} | **{n1/n*100:.1f} %** | "
          f"{e0/n0*100:.3f} % | {e1/n1*100:.3f} % | **{(e0+e1)/n*100:.3f} %** |")

print()
for name, g, cov in rows:
    print(f"- `{name}` join coverage {cov:.1f} %.")
print()
if len(rows) == 2:
    (_, a, _), (_, b, _) = rows
    sa = a[1][0] / (a[0][0] + a[1][0]) * 100
    sb = b[1][0] / (b[0][0] + b[1][0]) * 100
    print(f"Transferred share of accepted rows: {sa:.1f} % with the flag off, {sb:.1f} % at depth 300,")
    print(f"a change of {sb - sa:+.1f} points.\n")
print("Limits: one run of one set, and the lower entrapment estimate rather than the paired one the")
print("headline numbers use.\n")
EOF
echo done
