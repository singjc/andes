#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=192G
#SBATCH -t 06:00:00
# Do cross-run transferred rows carry their own false discovery cost?
#
# sxfeat found that the rows andes leaves beyond q = 0.1 on SCIEX are mostly transferred rows: `xfer`
# separates accepted from far at 2.06 pooled sd, with an accepted median of 0 and a far median of 1.
# That was about rejected rows. This asks the opposite and more important question, about the rows
# andes accepts. If a transferred row is accepted, is it as likely to be right as a row the run found
# for itself?
#
# This matters beyond one vendor. The fitted weights show the retrieval-depth flag moves the
# cross-run feature block from 2 to 4 % of the rescorer's weight up to 12 to 27 %, so that flag makes
# the search lean harder on exactly this evidence. If transferred rows are weaker, part of the depth
# gain is bought at a quality cost that a q value does not show.
#
# The entrapment label is the same one the grader uses: a protein name that ends with `_p_target`.
# The share of accepted rows that are entrapment is the FDRBench lower estimate, N_E/N, computed
# separately for transferred and non-transferred rows. Both sets are read, SCIEX and diaPASEF, so the
# answer is not about one vendor.
#
# Prediction, written before the numbers. I expect the transferred rows to carry a higher entrapment
# share than the rows found in the run itself, because that is the direction sxfeat points, but
# modestly, somewhere near 1.5 to 2 times. A ratio near 1 would mean transfer is as sound as a direct
# identification and the far-row signature is only about rows that transfer failed on. A ratio above
# 3 would mean the transfer step needs its own error control, and that every arm using depth 300
# should be re-read.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/xferfdp; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import glob, os

R = "/nfs/research/juan/singj/pr654/r96"
SETS = [("SCIEX PXD002952", f"{R}/andes/PXD002952", "default depth, 1 slice"),
        ("CI-diapasef", f"{R}/retr-ms4-k300/CI-diapasef", "depth 300, 4 slices")]
ALPHA = 0.01

print("# Do transferred rows cost accuracy where they are accepted?\n")
print("Entrapment label is the grader's own rule: a protein name that ends with `_p_target`. The")
print("share below is the FDRBench lower estimate, N_E/N, over the rows each arm accepts at")
print(f"q <= {ALPHA}, split by whether the row came from cross-run transfer.\n")

for name, d, cfg in SETS:
    pins = sorted(glob.glob(os.path.join(d, "study.*.pin")))
    if not pins:
        print(f"## {name}\n\nno merged PIN\n")
        continue
    pin = pins[0]
    stem = os.path.basename(pin)[:-len(".pin")]
    psm = os.path.join(d, stem + ".percolator.target.psms.txt")
    if not os.path.exists(psm):
        print(f"## {name}\n\nno target table for `{stem}`\n")
        continue

    # q value for each PSM id, from the rescored table.
    q = {}
    with open(psm) as f:
        h = f.readline().rstrip("\n").split("\t")
        i_id = 0
        i_q = h.index("q-value")
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= i_q:
                continue
            try:
                q[c[i_id]] = float(c[i_q])
            except ValueError:
                continue

    # xfer and the protein list for each PSM id, from the merged PIN that was rescored.
    groups = {0: [0, 0], 1: [0, 0]}      # xfer -> [accepted rows, entrapment rows]
    seen = matched = 0
    with open(pin) as f:
        h = f.readline().rstrip("\n").split("\t")
        if "xfer" not in h:
            print(f"## {name}\n\nno `xfer` column in `{os.path.basename(pin)}`\n")
            continue
        i_id, i_lab, i_x = h.index("SpecId"), h.index("Label"), h.index("xfer")
        i_pro = h.index("Proteins") if "Proteins" in h else len(h) - 1
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= max(i_x, i_pro) or c[i_lab] != "1":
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
            ent = bool(prots) and all(p.endswith("_p_target") for p in prots)
            groups[x][0] += 1
            groups[x][1] += 1 if ent else 0

    print(f"## {name} ({cfg})\n")
    print(f"From `{os.path.basename(pin)}`.\n")
    cov = matched / seen * 100 if seen else 0.0
    print(f"Join coverage: {matched:,} of {seen:,} target PIN rows carry a q value, {cov:.1f} %. A")
    print("figure well below 100 % means the two files do not key the same way and the table below")
    print("should not be read.\n")
    print("| rows | accepted | entrapment | share |")
    print("|---|---|---|---|")
    rates = {}
    for x, label in ((0, "found in this run"), (1, "transferred")):
        n, e = groups[x]
        if n:
            rates[x] = e / n
            print(f"| {label} | {n:,} | {e:,} | **{e/n*100:.3f} %** |")
        else:
            print(f"| {label} | 0 | 0 | - |")
    if 0 in rates and 1 in rates and rates[0] > 0:
        print(f"\nRatio, transferred against found in this run: **{rates[1]/rates[0]:.2f}x**\n")
    elif 0 in rates and rates[0] == 0 and 1 in rates:
        print(f"\nNo entrapment among the rows found in this run, so the ratio is undefined.\n")
    print()

print("A ratio near 1 means transfer is as sound as a direct identification. A large ratio means the")
print("transfer step needs its own error control, and that the retrieval-depth arms, which lean on")
print("cross-run evidence three to ten times harder, should be re-read.\n")
print("Limits: one run of each set, and the two sets differ in configuration as well as vendor. The")
print("entrapment share is the lower estimate, not the paired one the headline numbers use.\n")
EOF
echo "report written"
