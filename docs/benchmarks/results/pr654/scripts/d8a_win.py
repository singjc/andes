"""Mobility span of each diaPASEF window on D8a, to size a predicted-1/K0 gate.

Reads analysis.tdf (sqlite): DiaFrameMsMsWindows gives each window's scan range,
and the run's scan-to-1/K0 map is taken as linear between the global 1/K0 limits,
which is accurate enough for a width.
"""
import sqlite3, sys

d = sys.argv[1]
c = sqlite3.connect(f"{d}/analysis.tdf")
lo, hi = c.execute(
    "select min(cast(Value as real)), max(cast(Value as real)) from GlobalMetadata "
    "where Key in ('OneOverK0AcqRangeLower','OneOverK0AcqRangeUpper')"
).fetchone()
ns = c.execute("select max(NumScans) from Frames").fetchone()[0]
print(f"1/K0 range {lo} to {hi}, {ns} scans")
rows = c.execute(
    "select WindowGroup, ScanNumBegin, ScanNumEnd, IsolationMz, IsolationWidth "
    "from DiaFrameMsMsWindows order by WindowGroup, ScanNumBegin"
).fetchall()
span = (hi - lo) / ns
print(f"{len(rows)} windows, {span * ns:.3f} 1/K0 over {ns} scans")
for g, b, e, mz, w in rows[:8]:
    width = (e - b) * span
    print(f"  group {g} scans {b}-{e} mz {mz:.1f}+-{w/2:.1f} mobility span {width:.4f} "
          f"slice/8 {width / 8:.4f}")
widths = sorted((e - b) * span for _, b, e, _, _ in rows)
mid = widths[len(widths) // 2]
print(f"median window span {mid:.4f} 1/K0, at 8 slices {mid / 8:.4f} per slice")
