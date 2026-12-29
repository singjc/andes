# PR draft: ask for a diaPASEF mobility slice width, and let each window derive its count

**Status: do not open. The measurement answers the question and the answer is no.** The arm this
change exists to justify loses 10.1 % of precursors on D8a at an identical measured FDP, and a second
measurement explains why: a window's precursor count does not follow its mobility span, so a
span-proportional width allocates slices against the gradient. The branch stays as the record of a
measured negative. The sections below are kept in the order they were written, prediction before
result, so the reasoning that led to a wrong premise is visible next to the measurement that broke it.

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

| set | anchors, spread / one peak | spread, median sd | one peak, median sd | one peak as a full width at half maximum |
|---|---|---|---|---|
| D8a | 39,743 / 23,410 | 0.0180 | **0.0015** | **0.0035** |
| D6 | 2,327 / 1,370 | 0.0072 | **0.0016** | **0.0038** |
| D1 | 55,280 / 34,806 | 0.0045 | **0.0011** | **0.0026** |

Two things come out of the second column against the third. The spread is 12 times the single ion on
D8a, 4.5 times on D6 and 4.1 times on D1, so the first figure was mostly crowd on every set and most
of all on the densest one. And the single ion itself is **nearly the same on all three methods**,
0.0011 to 0.0016 1/K0 as a standard deviation, a factor of 1.5 across sets whose spreads differ by a
factor of 4. The ion is the fixed thing; the crowd around it is what varies.

A window therefore holds a number of ions that follows the window and not the physics: 88 ion widths
in a median D8a window, 33 in a D6 window, 144 in a D1 window. That is the argument for a width in
one sentence. The quantity a slice should be measured against is close to constant across methods,
while the window it has to divide is not, so a count cannot be carried from one method to another
and a width can.

It also puts the floor far away. Slices stop paying when a slice spans about one ion, and a slice
spans two N+1ths of its window, so D8a would need about 174 slices before a slice reached the ion
width. Fourteen slices, the deepest arm measured, still gives each slice about 12 ion widths. No arm
in this work is anywhere near the physical floor, so what bounds the slice count is cost alone.

One limit of the new measurement, stated because it cuts the same way. The walk stops at the first
rise, so a noisy profile can stop it after one step: the 10th percentile is 0.0003 on D8a and 0.0002
on D1, under one TIMS scan step, which means the walk went nowhere and those anchors pull the median
down. The medians of 0.0011 to 0.0016 are about three to four scan steps and the full widths about
seven to nine, which is the right order for a timsTOF mobility peak, so the medians are usable even
though their lower tails are not.

## What this does not claim

An earlier version of this page said the ion width cannot be compared between sets. That was a
statement about the spread, and the better measurement refutes it. The spread does vary four-fold
between these sets, 0.0045 on D1 against 0.0180 on D8a, and a window read in units of spread looks
7 ion widths wide on D8a and D6 and 35 on D1, which is where the claim came from. Measured one ion
at a time the figure is nearly constant instead, 0.0011 to 0.0016, so the earlier cross-set
comparison was measuring the crowd and the conclusion drawn from it was wrong.

What still does not follow is a default. A near-constant ion width does not fix a slice width,
because the useful width sits far above the ion: every arm measured runs at ten to a hundred ion
widths a slice and still pays, so the ion sets a floor and not a value. The flag therefore keeps no
default, and the number a user passes stays a number they measured or chose, not one this harness
fitted.

The case for this flag now rests on two measurements that point the same way, where it used to rest
on one. Within a run, window mobility spans differ by up to 3.1x, so no count gives two windows of
the same run the slice width that works. Across methods, the single-ion width is nearly constant
while the window spans are not, so the width is the quantity that carries and the count is not.

## Measured effect

**D8a: the width arm loses, and the prediction below was wrong.** Jobs 63055891 and 63055892,
graded by 63055893 (`r96/eval/width-D8a.json`), both from this branch's own binary:

| arm | wall | peak RSS | N at alpha 0.005 | its FDP | N at 0.01 | its FDP |
|---|---|---|---|---|---|---|
| `retr-ms4`, four slices a window, 96 slices | 2,139 s | 80.1 GB | **52,921** | 0.00488 | 55,411 | 0.00964 |
| `retr-ms1-x1228`, width 0.1228, 88 slices | 2,289 s | 77.0 GB | **47,565** | 0.00488 | 49,679 | 0.01031 |

**-10.1 % at alpha 0.005**, at exactly the same measured FDP (0.00488 in both arms), for 7 % more
wall time and 3.9 % less memory. The width arm also loses at a nominal 1 % q, -10.3 %, where its FDP
is slightly higher. There is no reading of this table in which span-proportional placement wins.

The arm did slice: a true one-slice D8a arm reports about 34,000 precursors, and this one reports
49,679, so the width replaced the count as intended and gave the 24 windows 88 slices between them.
The loss is also too large to be the 8 % fewer slices on its own. The slice dose-response on this set
is +26 % from 4 slices to 8, so 8 % fewer slices should cost about 3 %, and this costs 10 %. Roughly
seven of those ten points are placement rather than count.

### What that refutes

The prediction written before the arms ran said "small and positive, 0 to 2 %", with two named ways
to be wrong. The second one happened: **uniform placement beats span-proportional placement on D8a.**
Giving a wide window more slices and a narrow window fewer makes things worse, so the premise that a
slice should cover a fixed amount of 1/K0 is not supported by the first set that tested it.

A mechanism, now measured rather than asserted. `scripts/windensity.sbatch` (job 63101391) counts the
target PIN rows of one D8a run inside each of the 24 windows, against that window's share of the
run's scan range:

| window span, share of the scan range | windows | target rows a window | rows per unit span |
|---|---|---|---|
| 0.188 to 0.189, the narrowest | 7 | 151,155 to 167,457 | 800,690 to 887,044 |
| 0.224 to 0.389, the middle | 10 | 107,990 to 142,311 | 362,670 to 481,282 |
| 0.420 to 0.585, the widest | 7 | 143,649 to 153,424 | 249,036 to 342,320 |

**A window's precursor count barely follows its span.** Across all 24 windows the spans range 3.11x
and the row counts range 1.55x, and the correlation between the two is **-0.07**, which is nothing.
The density therefore runs the other way: 887,044 rows per unit 1/K0 in the narrowest window against
249,036 in the widest, a 3.6x range, with the narrowest windows holding the *most* precursors.

That is the whole explanation of the 10 % loss, and it is an argument against this flag rather than
for it. A slice's job is to separate co-eluting precursors. If every window holds about the same
number of precursors, then giving every window the same number of slices puts about the same number
of precursors in every slice, which is the allocation that equalises the work. A span-proportional
width does the opposite: it gives the wide, sparse window more slices than it needs and takes slices
away from the narrow, crowded window that holds more precursors than it. The arm lost because the
flag allocates against the gradient.

It also refutes the within-run argument this page opened with. Window spans do differ by 3.11x inside
one run, which was true and is still true, but the quantity that varies with span is not the one that
matters. The precursor count is what a slice has to divide, and that is already near-constant across
windows, so one count per run is close to the right answer and a width is not.

**CI-diapasef, job 63035535,** still running, is the second and fairer test, because there the width
asks for exactly as many slices as the count does, 128 against 128, so nothing is confounded by
count. On the measurement above it should lose too, and for the same reason.

One fault of my own in the measurement, recorded because it nearly produced a confident wrong answer.
The first run of `windensity.sbatch` compared the PIN's `ExpMass` with each window's isolation m/z.
`ExpMass` is the neutral mass, so the comparison was wrong by a factor of the charge: windows came
out empty, and the correlation read **+0.86**, the opposite sign to the corrected one. The fix is to
rebuild the m/z from the mass and the charge the PIN's own one-hot columns carry, after which 123
rows of 3.5 million fall outside every window and none falls in two. A number with the wrong sign and
a plausible magnitude is the dangerous kind.

### The arm designs, written before either ran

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

**Written before the arms landed, and refuted by the first of them.** The equal-cost design removes
the lever that does the work, which is simply having more slices: four slices against a width that
asks
for the same 128 spectra differ only in which windows get them. Under a count every window gets four,
so a wide window's slices are wide and a narrow window's are narrow; under this width the wide
windows take up to six and the narrow ones drop to two. The gain, if there is one, therefore has to
come from the wide windows, and the loss from the narrow ones giving slices up. CI-diapasef's spans
range 2.76x, so there is something to redistribute. The expectation is **small and positive, 0 to
2 %**, well under slicing's own +70.6 %, and the measured FDP should barely move because nothing
about the ranking changes. On D8a the width arm is also 8 % cheaper than the count, so matching the
count there would count as a win on cost rather than on precursors.

Two ways this prediction could fail, and what each would mean. If the width arm loses, uniform
placement is already better than span-proportional placement, and the right lever is the count after
all. If the width arm gains more than a few percent at equal cost, then placement matters far more
than this document assumes, and the next question is what the slices should be proportional to,
since span-proportional would then be only the first guess to beat.

## Destination

**The flag should not be proposed, and this draft should not become a pull request.** Its premise was
that a slice should cover a fixed amount of 1/K0, and the measurements say otherwise: the width arm
loses 10.1 % on D8a at an identical FDP, and the reason is that a window's precursor count is
near-constant while its span is not, so a count already allocates slices about evenly across
precursors and a width un-does that.

What the work leaves behind that is worth keeping:

- The measured single-ion 1/K0 width on three methods, 0.0011 to 0.0016, which puts the physical
  floor on slicing at about 174 slices a window on D8a and so tells every future slicing experiment
  that cost, not physics, is the binding limit.
- The per-window precursor counts, which say the quantity a slice divides is already even across
  windows. If anything ever replaces `--dia-mobility-slices`, it should be proportional to the
  precursors a window holds, and a uniform count is already close to that.
- `--dia-mobility-slices` keeps its current behaviour, untouched by this branch.

The code is correct and tested; it is the idea that the data rejects. The honest end for it is this
draft, not a pull request that would ask a maintainer to read a flag whose own arms argue against it.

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
