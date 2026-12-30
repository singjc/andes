#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=192G
#SBATCH -t 06:00:00
# Does the fair vote change where the accepted rows come from?
#
# Three levers have now been read on this axis. The mobility slice count moves it hard, -23.5 points
# of transferred share. The retrieval depth does not move it, -0.2. The keep does not move it either,
# within +-0.4 at three slice counts. The fair vote is the fourth and last lever in this benchmark.
#
# One matched pair is on disk, vnorm-ms8-v0 against vnorm-ms8-v1 on D6 at eight slices, the set and
# configuration where the fair vote gives +2.8 %. D6 has four runs with rescored tables, so cross-run
# transfer exists there. The D8a arms could not answer this, because D8a is a single run and the
# cross-run feature block holds exactly 0.0 % of the rescorer's weight.
#
# Prediction, written before the numbers. Flat, like the keep and like depth. The fair vote changes
# how the fragment-index vote scores peptides of different length, and length has nothing to do with
# which run an identification comes from. One lever has moved this axis and it was the one that
# changes which spectra exist, not the ones that change how candidates are scored. A move of more
# than a point would say the opposite and would belong in the fair vote draft.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/xferfdp; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/vote.md 2>&1
import glob, os

R = "/nfs/research/juan/singj/pr654/r96"
N = "/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96"
SETS = [("fair vote off", f"{R}/vnorm-ms8-v0/D6"),
        ("fair vote on", f"{R}/vnorm-ms8-v1/D6")]
ALPHA = 0.01
RUN = ""

print("# Does the fair vote change where the accepted rows come from?\n")
print("One matched pair on D6 at eight slices, the set where the fair vote gives +2.8 %. Entrapment")
print(f"is the grader's `_p_target` rule and the share is N_E/N over rows accepted at q <= {ALPHA}.\n")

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

if len(rows) == 2:
    so, sn = share(rows[0][1]), share(rows[1][1])
    print(f"Transferred share of accepted rows: {so:.1f} % with the fair vote off, {sn:.1f} % with it")
    print(f"on, a change of {sn - so:+.1f} points.\n")

print("Limits: one run of one set, and the lower entrapment estimate rather than the paired one the")
print("headline numbers use.\n")
EOF
echo done
