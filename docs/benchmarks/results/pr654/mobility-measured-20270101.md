# diaPASEF: slices from the run's measured ion mobility width, held-out sets, and the gap to DIA-NN

Date 2027-01-01. Branch `exp/dia-ms2-components` (singjc/andes), commit `48ee5b71`, on `main`
`f196dc33`. Slot `msd`, build job 63882546. Bench PR 654 harness, 96 threads, 400 GB, identical
resources for every arm.

## Why this page exists

The slice default went 1 to 8 to 14 to 20 because each larger count tested won. That rule picks a
fitted constant, and the user does not want fitted constants. This page replaces the count with a
quantity read from each run, and tests it on two diaPASEF sets that no earlier change was tuned on.

## Where andes stands against DIA-NN, measured (grader jobs 63879142, 63879143, 63879144)

andes is interpolated along its own alpha curve to DIA-NN's measured paired FDP. DIA-NN's measured
FDP is far below its nominal q, so this is the strict comparison. Same `pkb` binary for every andes
arm (`ccb8fcee`).

| set | DIA-NN N at its FDP | andes 1 slice | andes 20 slices | andes 20 slices + keep |
|---|---|---|---|---|
| D1, alpha 0.005 (FDP 0.0019) | 64,178 | 31.5 % | **112.4 %** | 116.1 % |
| D1, alpha 0.01 (FDP 0.0030) | 65,833 | 34.9 % | **117.4 %** | 119.7 % |
| D6, alpha 0.005 (FDP 0.0012) | 17,220 | 44.4 % | **73.4 %** | 72.6 % |
| D6, alpha 0.01 (FDP 0.0020) | 19,580 | 42.1 % | **72.3 %** | 69.9 % |
| CI-diapasef, alpha 0.005 (FDP 0.0020) | 87,474 | 25.9 % | **82.1 %** | 82.1 % |
| CI-diapasef, alpha 0.01 (FDP 0.0035) | 89,832 | 27.4 % | **84.4 %** | 84.7 % |

| set | DIA-NN wall / peak RSS | andes 20 slices wall / peak RSS |
|---|---|---|
| D1 | 79 min / 45 GB | 182 min / 155 GB |
| D6 | 20 min / 25 GB | 72 min / 76 GB |
| CI-diapasef | 162 min / 46 GB | 421 min / 156 GB |

So at 20 slices andes passes DIA-NN on D1 and is 16 to 28 % short on CI-diapasef and D6, at 2.3 to
3.6 times the wall time and about 3 times the memory. D6 has levelled off in slices (14 to 20 gave
+1.3 % at the looser match), so **D6's remaining gap is not slice resolution**. It needs its own
diagnosis.

## Held-out sets (added to the harness 2027-01-01, before any result on them)

| name | what | FASTA | why it is a fair holdout |
|---|---|---|---|
| D9 | HeLa / E. coli 20 %, one run each at 1, 10 and 100 ng, 2022, another lab | `he_fdrbench.fasta` | never run by andes before today |
| D6h | the second run of each D6 dilution | `hye_fdrbench.fasta` | same method as D6, different files; weaker |

Baselines launched 06:34 UTC: DIA-NN 63879519 (D9) and 63879522 (D6h); `pkb-ms1-q0` 63879520 and
63879523; `pkb-ms20-q0` 63879521 and 63879524.

## What the raw data says about mobility (probe, `crates/input/src/timstof/probe.rs`)

A test-only probe splits every summed MS2 peak of a sample of (frame, window) spectra into mobility
components with the reader's own MS1 splitter, and counts the MS1 ions inside each window.

| quantity | D6 (one 15 ng run, 229 spectra) | D1 (middle 3 GB of Condition A, 545 spectra) |
|---|---|---|
| MS2 points per (frame, window) | 14,798 | 55,972 |
| summed MS2 peaks | 5,980 | 10,741 |
| MS2 mobility components (4 points or more) | 545 | 2,072 |
| summed peaks with no component (too few points) | 93 % | 91 % |
| MS2 intensity inside components | 46 % | 64 % |
| MS2 intensity in summed peaks that hold 2 or more ions | **10 %** | **41 %** |
| window span, TIMS scans | 147 | 552 |
| MS1 ion components inside the window | 218 | 296 |
| MS1 ion component extent, median (q25 to q75) scans | 22 (15 to 40) | 35 (20 to 63) |
| MS1 ion component sd, median | 6.6 scans | 8.6 scans |

Three readings:

1. **Splitting MS2 peaks into components at the frame level does not work as planned.** More than
   90 % of summed MS2 peaks have too few points in one frame to form a component. The plan written
   this morning (split each MS2 peak, then let a candidate pick its component) rests on a premise the
   data refutes. It was not built.
2. **D1 gains more from slicing than D6 because more of its MS2 signal is merged ions**: 41 % of D1's
   MS2 intensity sits in peaks that hold two or more ions, against 10 % on D6.
3. **The ion mobility width is the same on both instruments in 1/K0.** 6.6 scans on D6 and 8.6 scans
   on D1 are 0.0057 and 0.0058 1/K0. The window spans are not: 0.126 against 0.374 1/K0.

## The change

`--dia-mobility-slices 0` (experiment switch on an existing flag, no new flag) measures the run's ion
mobility sd and places slice centres one sd apart, so each slice is 2 sd wide and each window's count
is twice its span over the width, less one (the existing slice geometry). The sd is the median over
the DIA parent MS1 frames of each frame's median MS1 component sd, converted to 1/K0 with the frame's
own TIMS calibration. It is read from the run's ions, with no identification and no number chosen by
hand.

Measured by the probe, before any arm: D6 sd **0.00577** 1/K0 gives **21.7 slices a window**; D1
(middle of the run only) sd **0.00677** gives **56.3 slices a window**.

D6 levelled off between 14 and 20 slices. The measured geometry asks for 21.7 there. **That is a
retrodiction the rule passed before it was run**: nothing in the rule was fitted to the D6 sweep.

## Predictions, written before any arm of this commit ran

Arms from one binary (`msd`): `msd-ms1-q0` (main behaviour), `msd-ms20-q0` (the current branch
default), `msd-ms0-q0` (measured). Compared at matched paired FDP, as before.

| set | ms0 against ms20 | cost against ms20 |
|---|---|---|
| D6 | within 2 % either way (about 22 slices against 20) | about the same |
| D6h | within 2 % either way | about the same |
| D1 | **+5 to +12 %** (about 56 slices against 20; the 14 to 20 step was still +7.8 %) | wall +40 to +80 %, peak RSS 250 to 380 GB |
| CI-diapasef | **+5 to +12 %** | as D1; peak RSS may hit the 400 GB limit |
| D9 | at least level with ms20 | unknown window spans |

How this can be wrong:

- **Memory.** D1 and CI-diapasef may run out of memory at about 56 slices a window. That is a cost
  failure, not a refutation of the rule, and it makes memory the next job.
- **The sd is biased.** The MS1 splitter merges shoulders (valley at half height), so its component
  sd may be wider than one ion. If the rule is right but the sd too wide, ms0 loses to ms20 on D1.
- **D1's gain is not resolution.** If ms0 is flat against ms20 on D1, the extra slices are not what
  D1 lacks, and D1's remaining gain came from something else that changed with the count.

The rule ships as the default, with the count flag removed, only if ms0 matches or beats ms20 on
every set, the two holdouts included, at a cost the nodes can carry.
