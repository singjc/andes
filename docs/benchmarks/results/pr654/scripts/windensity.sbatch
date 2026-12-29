#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 04:00:00
# Why did the span-proportional slice width lose 10 % on D8a? The hypothesis written in
# slicewidth-pr-draft.md is that ions are not spread evenly over 1/K0: a diaPASEF window is wide
# where mobility is sparse and narrow where the method crowds windows into the band that carries
# most precursors. If that is right, a width spends slices where there are few ions and starves the
# windows that hold many, which is the sign the arm showed.
#
# The test needs no new search. Each PIN row carries the precursor's 1/K0, and the window table of
# the same run carries each window's mobility span, so the precursors can be counted per window and
# plotted against that window's span.
#
# Prediction, written before the numbers: if the hypothesis holds, precursors per window should fall
# as window span rises, or at least rise far slower than the span does, so that precursors per unit
# 1/K0 is much higher in the narrow windows. If instead precursors per window is flat or rises with
# span, the hypothesis is wrong and the 10 % loss needs another explanation.
set -uo pipefail
O=/nfs/research/juan/singj/pr654/r96/eval/windensity; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import glob, os, sqlite3
import numpy as np

R = "/nfs/research/juan/singj/pr654/r96"
C = "/nfs/research/juan/singj/opendia"
D8A = f"{C}/evshare-20261126/data/20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d"

print("# Are precursors spread evenly over a diaPASEF window's mobility?\n")

def windows(d_dir):
    """Each DIA window's scan range, m/z centre and isolation width, from the .d analysis.tdf.

    Only each window's share of the run's full scan range is read from this, so the scan-to-1/K0
    calibration is not needed: inside one run the map is common to every window, and a share of the
    scan range is a share of the mobility range whatever that map is.
    """
    tdf = os.path.join(d_dir, "analysis.tdf")
    if not os.path.exists(tdf):
        return []
    con = sqlite3.connect(f"file:{tdf}?mode=ro", uri=True)
    try:
        return con.execute(
            "SELECT ScanNumBegin, ScanNumEnd, IsolationMz, IsolationWidth "
            "FROM DiaFrameMsMsWindows"
        ).fetchall()
    except sqlite3.Error as e:
        print(f"tdf read failed: {e}")
        return []
    finally:
        con.close()

for ds, d_glob in [("D8a", D8A)]:
    ds_dirs = sorted(glob.glob(d_glob))
    if not ds_dirs:
        print(f"{ds}: no .d found at {d_glob}\n")
        continue
    rows = windows(ds_dirs[0])
    if not rows:
        print(f"{ds}: no window table\n")
        continue
    scan_min = min(r[0] for r in rows)
    scan_max = max(r[1] for r in rows)
    spans = [(r[1] - r[0]) / (scan_max - scan_min) for r in rows]
    print(f"## {ds}: {len(rows)} windows, scan range {scan_min}-{scan_max}\n")
    print("| window | m/z | scan begin | scan end | share of the scan range |")
    print("|---|---|---|---|---|")
    for i, (b, e, mz, w) in enumerate(rows):
        print(f"| {i} | {mz:.1f} | {b} | {e} | {(e - b) / (scan_max - scan_min):.3f} |")
    print()
    arr = np.array(spans)
    print(f"Span share: min {arr.min():.3f}, median {np.median(arr):.3f}, max {arr.max():.3f}, "
          f"max/min {arr.max() / max(arr.min(), 1e-9):.2f}\n")

    # Precursors per window, from a stored PIN of the four-slice arm. The PIN has no window column,
    # so each row is assigned to the window whose m/z range covers its precursor m/z; rows that fall
    # in no window or in several are counted separately rather than split.
    pin = sorted(glob.glob(f"{R}/retr-ms4/{ds}/*.pin"))
    if not pin:
        pin = sorted(glob.glob(f"{R}/andes-ms4/{ds}/*.pin"))
    if not pin:
        print("no four-slice PIN for this set, so precursor counts are not available\n")
        continue
    print(f"Counting precursors from `{os.path.basename(pin[0])}`.\n")
    edges = [(mz - w / 2.0, mz + w / 2.0, i) for i, (b, e, mz, w) in enumerate(rows)]
    counts = [0] * len(rows)
    none_win = 0
    many_win = 0
    with open(pin[0]) as f:
        h = f.readline().rstrip("\n").split("\t")
        # ExpMass is the neutral monoisotopic mass, not the m/z: a row of this file reads
        # ExpMass 847.40356 for a peptide a 2+ precursor would carry at m/z 424.7. The first
        # version of this script compared ExpMass with the isolation m/z directly, which put many
        # rows in no window at all and made the correlation below meaningless. The m/z is rebuilt
        # from the mass and the charge the PIN's own one-hot columns carry.
        try:
            i_lab = h.index("Label")
            i_mass = h.index("ExpMass")
            zs = [(h.index(f"charge{z}"), float(z)) for z in (2, 3, 4) if f"charge{z}" in h]
        except ValueError:
            print(f"PIN columns not as expected: {h[:12]}")
            continue
        if not zs:
            print("PIN has no charge columns, so the m/z cannot be rebuilt")
            continue
        no_charge = 0
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= max(i_lab, i_mass) or c[i_lab] != "1":
                continue
            z = next((zz for i, zz in zs if i < len(c) and c[i] == "1"), None)
            if z is None:
                no_charge += 1
                continue
            try:
                mz = (float(c[i_mass]) + z * 1.00727646) / z
            except ValueError:
                continue
            hit = [i for lo, hi, i in edges if lo <= mz <= hi]
            if not hit:
                none_win += 1
            elif len(hit) > 1:
                many_win += 1
            else:
                counts[hit[0]] += 1
    print(f"Rows in no window: {none_win:,}. Rows in more than one: {many_win:,}. "
          f"Rows with no charge column set: {no_charge:,}. These are reported, not shared out.\n")
    print("| window | span share | target rows | rows per unit span |")
    print("|---|---|---|---|")
    for i, (b, e, mz, w) in enumerate(rows):
        s = (e - b) / (scan_max - scan_min)
        print(f"| {i} | {s:.3f} | {counts[i]:,} | {counts[i] / max(s, 1e-9):,.0f} |")
    print()
    cs = np.array(counts, dtype=float)
    if cs.sum() > 0 and len(cs) > 2:
        r = np.corrcoef(arr, cs)[0, 1]
        print(f"Correlation between a window's span share and its target row count: **{r:+.2f}**.")
        print("A negative value supports the hypothesis that wide windows are the sparse ones, so a")
        print("span-proportional width spends slices where there are fewest ions. A positive value")
        print("refutes it and the 10 % loss needs another cause.\n")
EOF
echo "report written"
