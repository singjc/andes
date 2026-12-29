# PR draft: ask for a diaPASEF mobility slice width, and let each window derive its count

**Status: draft. Not opened. Do not open without the maintainer's approval.**

Branch: `exp/dia-mobility-slice-width`, tip `8aa2754`, stacked on `fix/dia-retrieval-depth-k`
(`539b5e41`), which is stacked on `main` at `f196dc33`. 8 files, +122 and -4 lines, one flag, no new
constant.

## Title

feat(dia): ask for a mobility slice width, and let each window derive its count

## What this changes

`--dia-mobility-slices N` splits every diaPASEF isolation window into the same number of mobility
slices. This adds `--dia-mobility-slice-width W`, which asks for the slice width in 1/K0 instead.
Each window then takes the count its own mobility span needs, read from that frame's own TIMS
mobility calibration. A slice spans two N+1ths of its window, so the count is twice the span over the
width, less one. That is the geometry already in `mobility_slices`, not a new number. A window with
too few TIMS scans for its count stays whole, so the instrument's scan granularity bounds the count
without a cap.

The width replaces the count when it is given. The flag is hidden and unset while the measurement
runs.

## Why

A slice count is a search parameter. A window's mobility span is a property of the acquisition
method, and it is not one value a run.

| set | windows | min span | median | max | max/min |
|---|---|---|---|---|---|
| D8a | 24 | 0.1875 | 0.3071 | 0.5840 | **3.11** |
| D6 | 33 | 0.1193 | 0.1261 | 0.1313 | 1.10 |
| D1 | 32 | 0.1992 | 0.3741 | 0.5490 | **2.76** |
| CI-diapasef | 32 | 0.1992 | 0.3741 | 0.5490 | **2.76** |

Spans in 1/K0, read from `DiaFrameMsMsWindows`, the table the reader slices on. Every window of all
seven runs read has its own scan range. So one count gives one search a threefold range of slice
widths: on CI-diapasef at four slices the narrowest window gets slices of 0.0797 1/K0 and the widest
gets 0.2196. No single count, however carefully chosen, can give the whole run the slice width that
works.

The width that works has a measurable scale, and the first attempt to measure it was wrong by an
order of magnitude. `dia_ms1_mobility_width` takes the intensity-weighted 1/K0 spread of a confident
precursor's MS1 peaks over the gate scans. `dia_ms1_mobility_peak_width` instead walks out from the
strongest scan while the mobility profile keeps falling, so it stops at the first rise and covers
one ion rather than every species inside the gate's ppm tolerance:

| set | anchors | spread, median sd | one peak, median sd | one peak as a full width at half maximum |
|---|---|---|---|---|
| D8a | 39,743 spread / 23,410 peak | 0.0180 | **0.0015** | **0.0035** |
| D6 | pending | 0.0072 | pending | pending |
| D1 | pending | 0.0045 | pending | pending |

On D8a the single ion is **12 times narrower** than the spread, so the first figure was almost all
crowd and almost no ion. A D8a window of median span 0.3071 is therefore about **88 single-ion
widths** wide, not the 7 the spread implied. Eight slices are nowhere near the floor on this set,
and neither would 14 be. The floor is real but it is far below any slice count measured so far, so
it does not bound the arms in this document; what bounds them is cost.

One limit of the new measurement, stated because it cuts the same way. The walk stops at the first
rise, so a noisy profile can stop it after one step: the 10th percentile reads 0.0003 1/K0, which is
under one TIMS scan step and means the walk went nowhere. Those anchors pull the median down. The
median of 0.0015 is about four scan steps, and a full width of 0.0035 is about nine, which is the
right order for a timsTOF mobility peak, so the median is usable even though its lower tail is not.

## What this does not claim

The ion width cannot be compared between sets when it is measured as a spread. A third set, D1,
reads 0.011 against D8a's 0.042 from 55,280 anchors, so a D1 window is 35 of those spreads wide
where a D6 and a D8a window are about 7. The spread covers every MS1 peak inside the gate's ppm
tolerance, so it mixes one ion's width with the separation of other species at that m/z, and a
crowded set reads wider for that reason alone. The D8a pair above measures that directly: the
spread is 12 times the single ion. Neither figure yields a constant number of ions a window, and
the cross-set comparison of spreads says nothing about ion width at all.

The case for this flag therefore rests on the within-run spread alone, which does not depend on the
cross-set comparison: an ion's width does not follow the span of the window it happens to fall in,
while a count makes every window the same.

## Measured effect

Pending, on two sets and in both cases at a matched cost rather than a larger one.

**CI-diapasef, job 63035535.** `--dia-mobility-slice-width 0.1496` against the stored four-slice arm
at the same depth. Computed from the window table beforehand, that width asks for **exactly 128 slice
spectra and four slices a window also asks for 128**, while the width gives each window between two
and six by its own span. So the arms spend the same and differ only in where the slices go.

**D8a, jobs 63055891 and 63055892.** `--dia-mobility-slice-width 0.1228` against four slices a
window, both from this branch's own binary, so the comparison does not cross commits. There the width
asks for 88 slices against the count's 96, so it is 8 % cheaper as well.

These sections will hold the graded numbers at matched paired entrapment FDP, with runtime, peak
resident size and CPU efficiency, or they will say the arms found nothing. A gain at a matched cost
is a gain from placing slices better; that is the only claim this change can make, and if the arms do
not show one then placement does not matter and the flag should not be proposed.

## Destination

The flag's destination is to replace `--dia-mobility-slices`, because a count cannot be right for two
windows of the same run at once. The width itself can then come from the data: andes already measures
a precursor's own 1/K0 peak width during calibration, and one ion a slice is a rule rather than a
tuned number. Until the arms support that, the flag stays hidden and unset, and `--dia-mobility-slices`
keeps its current behaviour untouched.

## Verification

`cargo check -p input -p search -p andes --all-targets` clean. `cargo clippy` clean with the
benchmark features and with default features, the two runs GitHub CI does. 383 input tests and 1,401
andes tests pass on the build slot at `8aa2754`, including a new test that the count a width asks for
puts the slice width back where it was asked for, on the four measured spans, and that a window
narrower than one slice stays whole.

Formatting touches only the lines this change adds: `rustfmt --check` reports the same number of
differences per file as the base commit does, so the change adds no formatting debt and no unrelated
reformatting.

## Credit

The mobility slicing this builds on is andes's own. The benchmark design, the paired entrapment FDP
and the harness follow OpenDIA, and the rescoring lineage is mProphet, PyProphet and OpenSWATH.
