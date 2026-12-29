#!/bin/bash
#SBATCH -J winspread
#SBATCH -t 0:30:00
#SBATCH --mem=16G
#SBATCH -c 2
#SBATCH -o /nfs/research/juan/singj/pr654/r96/eval/winspread/slurm-%j.out
# Does a window's mobility span differ inside one run, or only between runs?
#
# winspan.sbatch (job 63014849) reported one median span a set, which is enough to show that one
# global slice count cannot serve four sets. It does not say whether --dia-mobility-slice-width
# changes anything inside a single run. If every window of a run has the same span, a width is only
# a portable way to write a count. If the spans differ, a width also gives the wide windows more
# slices than the narrow ones within the same search, which a count cannot do.
#
# Reads DiaFrameMsMsWindows, the same table the reader slices on, and reports the span distribution
# over the windows of each run, plus the slice count a width of 0.05 1/K0 would give the narrowest
# and the widest window.
set -u
O=/nfs/research/juan/singj/pr654/r96/eval/winspread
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
    "D8a": f"{EV}/data/*HeLa_400ng_diaPASEF*.d",
    "D6": f"{P}/data/D6/200SPD_DIA_075ng_Final/*.d",
    "D1": f"{P}/data/D1/*.d",
    "CI-diapasef": f"{CI}/data/diapasef/*.d",
}


def count_for(span, width):
    """The count slices_for_span gives: a slice spans two N+1ths of its window."""
    if span <= 0 or width <= 0:
        return 1
    n = round(2.0 * span / width) - 1
    return max(1, n)


print("# Does a diaPASEF window's mobility span differ inside one run?\n")
print("Spans in 1/K0. `distinct` counts the different scan ranges among the run's windows.")
print("`N lo` and `N hi` are the slice counts a width of 0.05 1/K0 gives the narrowest and the")
print("widest window of that run.\n")
print("| set | run | windows | distinct | min | median | max | max/min | N lo | N hi |")
print("|---|---|---|---|---|---|---|---|---|---|")

for name, pat in sets.items():
    ds = sorted(glob.glob(pat))
    if not ds:
        print(f"| {name} | no .d found at `{pat}` | | | | | | | | |")
        continue
    for d in ds[:2]:
        try:
            c = sqlite3.connect(f"{d}/analysis.tdf")
            lo, hi = c.execute(
                "select min(cast(Value as real)), max(cast(Value as real)) from GlobalMetadata "
                "where Key in ('OneOverK0AcqRangeLower','OneOverK0AcqRangeUpper')"
            ).fetchone()
            ns = c.execute("select max(NumScans) from Frames").fetchone()[0]
            rows = c.execute(
                "select ScanNumBegin, ScanNumEnd from DiaFrameMsMsWindows"
            ).fetchall()
            c.close()
        except Exception as e:
            print(f"| {name} | `{d.split('/')[-1]}` | read failed: {e} | | | | | | | |")
            continue
        per_scan = (hi - lo) / ns
        spans = sorted((e - b) * per_scan for b, e in rows)
        ratio = spans[-1] / spans[0] if spans[0] > 0 else float("inf")
        print(
            f"| {name} | `{d.split('/')[-1][:34]}` | {len(rows)} | {len(set(rows))} | "
            f"{spans[0]:.4f} | {st.median(spans):.4f} | {spans[-1]:.4f} | {ratio:.2f} | "
            f"{count_for(spans[0], 0.05)} | {count_for(spans[-1], 0.05)} |"
        )

print("\nA max/min of 1.00 with one distinct scan range means every window of the run covers the")
print("same mobility range, so inside that run a width and a count say the same thing and the width")
print("only helps across runs. Any larger ratio means the width also redistributes slices inside")
print("the run, giving the wide windows more and the narrow ones fewer.")
PY
echo done
