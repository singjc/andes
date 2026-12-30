#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=192G
#SBATCH -t 06:00:00
# Depth or slices: which setting stops the borrowing?
#
# `xferdepth.sbatch` (job 63253327) found that the deeper CI-diapasef arm accepts more than twice as
# many rows while transferring fewer of them, 32.0 % down to 8.3 %, with FDP flat. I then had to admit
# that the pair changed two settings at once, the retrieval depth and the mobility slice count, so the
# effect belonged to the configuration and not to the depth parameter.
#
# That caveat turned out to be unnecessary. Four arms of the same run are on disk and they form a
# complete 2x2: andes at 1 slice and depth 100, retr-ms1-k300 at 1 slice and depth 300, andes-ms4 at
# 4 slices and depth 100, retr-ms4-k300 at 4 slices and depth 300. Each depth was confirmed from the
# arm's own search log, which prints the candidates per spectrum, and not from the directory name.
#
# Prediction, written before the numbers. Depth owns most of it. A deeper candidate pool is what lets
# a run score a precursor for itself instead of borrowing a neighbour's answer, and slicing acts on
# which spectra exist rather than on how many candidates each one gets. I expect the depth margin to
# be large at both slice counts and the slice margin to be small at both depths. If instead both
# margins are large, the two settings do separate jobs and the earlier caveat stands as written.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/xferfdp; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/grid.md 2>&1
import glob, os

R = "/nfs/research/juan/singj/pr654/r96"
SETS = [("1 slice, depth 100", f"{R}/andes/CI-diapasef"),
        ("1 slice, depth 300", f"{R}/retr-ms1-k300/CI-diapasef"),
        ("4 slices, depth 100", f"{R}/andes-ms4/CI-diapasef"),
        ("4 slices, depth 300", f"{R}/retr-ms4-k300/CI-diapasef")]
ALPHA = 0.01
RUN = "Alpha_01"

print("# Depth or slices: which one stops the borrowing?\n")
print("A full 2x2 on the same CI-diapasef run. Every depth is read from each arm's own search log,")
print("not from its directory name. Entrapment is the grader's `_p_target` rule and the share is")
print(f"N_E/N over rows accepted at q <= {ALPHA}.\n")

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

if len(rows) == 4:
    s11, s13, s41, s43 = [share(g) for _, g, _ in rows]
    print("Transferred share of accepted rows, as a 2x2 in points:\n")
    print("| | depth 100 | depth 300 | depth effect |")
    print("|---|---|---|---|")
    print(f"| 1 slice | {s11:.1f} % | {s13:.1f} % | **{s13 - s11:+.1f}** |")
    print(f"| 4 slices | {s41:.1f} % | {s43:.1f} % | **{s43 - s41:+.1f}** |")
    print(f"| slice effect | **{s41 - s11:+.1f}** | **{s43 - s13:+.1f}** | |")
    print()
    print("The two margins say which setting stops the borrowing. If the depth column moves and the")
    print("slice row does not, depth owns the effect, and the caveat on the earlier pair is answered.\n")
print("Limits: one run of one set, and the lower entrapment estimate rather than the paired one the")
print("headline numbers use.\n")
EOF
echo done
