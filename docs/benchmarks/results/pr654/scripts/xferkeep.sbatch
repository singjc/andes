#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=192G
#SBATCH -t 06:00:00
# Does the keep change where the accepted rows come from?
#
# The 2x2 in `xfergrid.sbatch` (job 63256210) showed that the mobility slice count, and not the
# retrieval depth, decides how much a run borrows from its neighbours: -23.5 points of transferred
# share against -0.2 for depth. The keep is the third lever in this benchmark and nobody has read it
# on that axis. Its own PR body is being held back, so this is the right moment.
#
# Three matched pairs are on disk for the same CI-diapasef run, all at depth 300, at 1, 4 and 8
# slices. The 8-slice pair lives under the nobackup root and the other two under the research root.
#
# Prediction, written before the numbers, and written with less confidence than the last three.
# I have now predicted the mechanism three times in a row and been wrong three times. The keep adds
# evidence to a run rather than candidates to a pool, so I expect a small fall in the transferred
# share, well under the slice effect, and I expect it at every slice count. The outcome that would
# matter more is the opposite one: if the keep raises the transferred share, its identification gain
# leans on the rows that carry 1.8 to 2.9 times the entrapment rate, and the keep PR body has to say
# so.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/xferfdp; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/keep.md 2>&1
import glob, os

R = "/nfs/research/juan/singj/pr654/r96"
N = "/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96"
SETS = [("1 slice, keep off", f"{R}/retr-ms1-k300/CI-diapasef"),
        ("1 slice, keep on", f"{R}/pkeep-ms1-q1-k300/CI-diapasef"),
        ("4 slices, keep off", f"{R}/retr-ms4-k300/CI-diapasef"),
        ("4 slices, keep on", f"{R}/pkeep-ms4-q1-k300/CI-diapasef"),
        ("8 slices, keep off", f"{N}/retr-ms8-k300/CI-diapasef"),
        ("8 slices, keep on", f"{N}/pkeep-ms8-q1-k300/CI-diapasef")]
ALPHA = 0.01
RUN = "Alpha_01"

print("# Does the keep change where the accepted rows come from?\n")
print("Three matched keep pairs on the same CI-diapasef run, all at depth 300, at 1, 4 and 8 mobility")
print("slices. Entrapment is the grader's `_p_target` rule and the share is N_E/N over rows accepted")
print(f"at q <= {ALPHA}.\n")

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
def share(g):
    n = g[0][0] + g[1][0]
    return g[1][0] / n * 100 if n else float("nan")

print("| slices | transferred share, keep off | keep on | change |")
print("|---|---|---|---|")
for i in range(0, len(rows) - 1, 2):
    off, on = rows[i], rows[i + 1]
    so, sn = share(off[1]), share(on[1])
    label = off[0].split(",")[0]
    print(f"| {label} | {so:.1f} % | {sn:.1f} % | **{sn - so:+.1f} points** |")
print()

print("Limits: one run of one set, and the lower entrapment estimate rather than the paired one the")
print("headline numbers use.\n")
EOF
echo done
