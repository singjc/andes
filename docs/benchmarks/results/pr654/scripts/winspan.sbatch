#!/bin/bash
#SBATCH -J winspan
#SBATCH -t 0:30:00
#SBATCH --mem=16G
#SBATCH -c 2
#SBATCH -o /nfs/research/juan/singj/pr654/r96/eval/winspan/slurm-%j.out
# The mobility span of a diaPASEF isolation window on every diaPASEF set in the benchmark, which is
# the numerator of a derived slice count. d8a_win.py measured this on D8a only. Reads analysis.tdf,
# where DiaFrameMsMsWindows holds each window's TIMS scan range and GlobalMetadata holds the run's
# 1/K0 acquisition range; the scan-to-1/K0 map is taken as linear between the limits, which is
# accurate enough for a width.
set -u
O=/nfs/research/juan/singj/pr654/r96/eval/winspan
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

print("# Mobility span of a diaPASEF isolation window, by dataset\n")
print("The numerator of a derived slice count. A slice at N is the span over N, since neighbouring")
print("slices overlap by half and each spans two N+1ths of the scan range.\n")
print("| Set | Run | Windows | 1/K0 range | Scans | Median window span | span/8 | span/16 |")
print("|---|---|---|---|---|---|---|---|")

for name, pat in sets.items():
    ds = sorted(glob.glob(pat))
    if not ds:
        print(f"| {name} | no .d found at `{pat}` | | | | | | |")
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
            print(f"| {name} | `{d.split('/')[-1]}` | read failed: {e} | | | | | |")
            continue
        per_scan = (hi - lo) / ns
        spans = sorted((e - b) * per_scan for b, e in rows)
        mid = st.median(spans)
        print(
            f"| {name} | `{d.split('/')[-1][:40]}` | {len(rows)} | {lo:.3f}-{hi:.3f} | {ns} | "
            f"{mid:.4f} | {mid/8:.4f} | {mid/16:.4f} |"
        )

print("\nA slice is useful only while it stays wider than the mobility peak of a real ion. That width")
print("is the denominator, and andes does not measure it yet: the MS1 gate's learned margin is an")
print("anchor's distance from its own slice, so it is a function of the slicing already in force.")
PY
echo done
