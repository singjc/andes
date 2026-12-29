#!/bin/bash
#SBATCH -J slicespan
#SBATCH -t 0:40:00
#SBATCH --mem=64G
#SBATCH -c 4
#SBATCH -o /nfs/research/juan/singj/pr654/r96/eval/slicespan/slurm-%j.out
# How many mobility slices one precursor is identified in, at eight slices.
#
# This is the denominator a derived slice count needs, measured without circularity. The MS1 gate's
# learned margin cannot serve, because it is an anchor's distance from its own slice and so is a
# function of the slicing in force. This instead asks the data: neighbouring slices overlap by half,
# so an ion narrower than a slice must appear in one or two of them, and a wider ion appears in more.
#
# If the median is two, slices at eight are already wider than an ion and a finer count would still
# pay. If it is four or more, eight is already finer than the ion and the gain must come from
# somewhere else.
set -u
O=/nfs/research/juan/singj/pr654/r96/eval/slicespan
mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'PY' > $O/report.md 2>&1
import glob
import collections
import statistics as st

import pyarrow.parquet as pq

R = "/nfs/research/juan/singj/pr654/r96"

print("# How many mobility slices does one precursor appear in?\n")
print("Rows of the stored pass-2 table of the eight-slice arms, grouped by peptidoform and charge.")
print("Slices of one window overlap by half, so the floor for an ion narrower than a slice is two.\n")
print("| Arm | Set | Rows | Precursors | Median slices | 75th | 90th | Share at 1-2 |")
print("|---|---|---|---|---|---|---|---|")

for arm, ds in [("retr-ms8-k300", "D8a"), ("retr-ms8-k300", "D6"),
                ("pkeep-ms8-q1-k300", "D8a")]:
    files = sorted(glob.glob(f"{R}/{arm}/{ds}/*dia_pass2.parquet"))
    if not files:
        print(f"| {arm} | {ds} | no pass-2 table | | | | | |")
        continue
    # One run is enough for a width; the first file keeps the read small.
    t = pq.read_table(files[0], columns=["spec_id", "peptide", "charge", "decoy"])
    d = t.to_pandas()
    d = d[~d["decoy"].astype(bool)]
    per = d.groupby(["peptide", "charge"])["spec_id"].nunique()
    vals = sorted(per.tolist())
    if not vals:
        print(f"| {arm} | {ds} | 0 target rows | | | | | |")
        continue
    q = lambda f: vals[min(len(vals) - 1, int(len(vals) * f))]
    low = sum(1 for v in vals if v <= 2) / len(vals)
    print(
        f"| `{arm}` | {ds} | {len(d):,} | {len(vals):,} | {st.median(vals):.0f} | "
        f"{q(0.75)} | {q(0.90)} | {100*low:.1f} % |"
    )
    hist = collections.Counter(min(v, 10) for v in vals)
    print(f"\n{arm} {ds} distribution (10 means ten or more):\n")
    print("| slices | precursors |")
    print("|---|---|")
    for k in sorted(hist):
        print(f"| {k} | {hist[k]:,} |")
    print()

print("\nA spec_id is one scored spectrum, and at eight slices each window contributes eight of them")
print("per cycle, so a count above two also collects the precursor's elution across cycles. Read the")
print("number as an upper bound on the mobility spread, not as the spread itself.")
PY
echo done
