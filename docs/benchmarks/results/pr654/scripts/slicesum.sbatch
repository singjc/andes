#!/bin/bash
#SBATCH -J slicesum
#SBATCH -t 0:20:00
#SBATCH --mem=8G
#SBATCH -c 2
#SBATCH -o /nfs/research/juan/singj/pr654/r96/eval/slicesum/slurm-%j.out
# How many slice spectra a width asks for, per window and in total, against what a count gives.
#
# The width arm (job 63035535) runs --dia-mobility-slice-width 0.1496 on CI-diapasef against the
# stored four-slice arm. This computes, from DiaFrameMsMsWindows alone, the slice count that width
# gives each window and the sum over the run's windows, so the arm's own spectra total can be checked
# against a number written before it finishes. It uses the same formula as slices_for_span: a slice
# spans two N+1ths of its window, so the count is twice the span over the width, less one, at least 1.
set -u
O=/nfs/research/juan/singj/pr654/r96/eval/slicesum
mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'PY' > $O/report.md 2>&1
import glob
import sqlite3
import statistics as st

P = "/nfs/research/juan/singj/opendia/pridebench-20261130"
EV = "/nfs/research/juan/singj/opendia/evshare-20261126"
CI = "/nfs/research/juan/singj/opendia/ci-benchmark"

sets = {
    "CI-diapasef": f"{CI}/data/diapasef/*.d",
    "D8a": f"{EV}/data/*HeLa_400ng_diaPASEF*.d",
    "D6": f"{P}/data/D6/200SPD_DIA_075ng_Final/*.d",
}
WIDTHS = [0.1496, 0.0831, 0.05, 0.042]


def count_for(span, width):
    if span <= 0 or width <= 0:
        return 1
    return max(1, round(2.0 * span / width) - 1)


print("# Slice spectra a width asks for, against what a count gives\n")
print("One window of a diaPASEF run becomes N slice spectra a frame. The table gives the sum of N")
print("over a run's windows, which is what the slice count multiplies the spectra total by.\n")
print("| set | run | windows | sum N at 4 | 0.1496 | 0.0831 | 0.0500 | 0.0420 |")
print("|---|---|---|---|---|---|---|---|")

for name, pat in sets.items():
    ds = sorted(glob.glob(pat))
    if not ds:
        print(f"| {name} | none at `{pat}` | | | | | | |")
        continue
    d = ds[0]
    c = sqlite3.connect(f"{d}/analysis.tdf")
    lo, hi = c.execute(
        "select min(cast(Value as real)), max(cast(Value as real)) from GlobalMetadata "
        "where Key in ('OneOverK0AcqRangeLower','OneOverK0AcqRangeUpper')"
    ).fetchone()
    ns = c.execute("select max(NumScans) from Frames").fetchone()[0]
    rows = c.execute("select ScanNumBegin, ScanNumEnd from DiaFrameMsMsWindows").fetchall()
    c.close()
    per_scan = (hi - lo) / ns
    spans = [(e - b) * per_scan for b, e in rows]
    sums = [sum(count_for(s, w) for s in spans) for w in WIDTHS]
    print(
        f"| {name} | `{d.split('/')[-1][:30]}` | {len(spans)} | {4 * len(spans)} | "
        + " | ".join(str(x) for x in sums)
        + " |"
    )
    per = [count_for(s, WIDTHS[0]) for s in spans]
    print(
        f"| | counts at 0.1496, low to high | | | {min(per)} to {max(per)}, "
        f"median {st.median(per):.0f} | | | |"
    )

print("\nA count of 4 gives every window 4 slices. A width gives the wide windows more and the narrow")
print("ones fewer, so the sum can match while the placement differs, which is the comparison the")
print("equal-cost arm makes.")
PY
echo done
