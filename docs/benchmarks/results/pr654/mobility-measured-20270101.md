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

## D6's gap is in pass 1, and it is short peptides (measured while the arms ran)

D6 levelled off in slices, so its gap to DIA-NN needs another cause. `scripts/gap_funnel.py`
(job 63883542) follows every DIA-NN precursor at Q.Value <= 0.01 through andes `pkb-ms20-q0`, per
run. The key is (stripped sequence, charge).

| D6 run | found by both | never in the pass-1 PIN | in the study PIN, lost at scoring | DIA-NN median log10 quantity, both / never nominated |
|---|---|---|---|---|
| 15 ng | 15,864 | **9,085** | 1,632 | 4.62 / 4.51 |
| 3 ng | 12,509 | **5,040** | 1,626 | 3.96 / 3.88 |
| 1.5 ng | 11,644 | **3,202** | 1,207 | 3.71 / 3.59 |
| 0.75 ng | 9,403 | **2,188** | (see tsv) | (see tsv) |

**The missing precursors are never nominated, and they are not faint.** Their DIA-NN quantity is
within 0.1 log10 of the precursors both tools find. The scoring loss is a third to a quarter of the
nomination loss.

`scripts/gap_space.py` (jobs 63883751, 63884141) shows they are in andes's search space. Charge,
missed cleavages and protein N-terminus match the found set, and both tools search charges 2 to 4,
one missed cleavage, length 7 to 30. What differs is length and whether andes saw the sequence at
all:

| D6 run | median length, both / never nominated | same sequence in the pass-1 PIN at another charge, both / never |
|---|---|---|
| 15 ng | 13 / 10 | 96 % / 10 % |
| 3 ng | 12 / 10 | 87 % / 5 % |
| 1.5 ng | 12 / 10 | 85 % / 4 % |
| 0.75 ng | 12 / 10 | 78 % / 3 % |

Never-nominated share of the DIA-NN precursors, by length, on the 15 ng run:

| length | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 15 | 17 | 19 |
|---|---|---|---|---|---|---|---|---|---|---|
| never nominated | 52 % | 40 % | 31 % | 26 % | 21 % | 16 % | 10 % | 10 % | 6 % | 5 % |

The share falls steadily with length. A short peptide has fewer fragments, so it has fewer votes to
reach the index's three-match floor and the vote cut, and fewer chances to clear the MS1 gate's
checks in a crowded low-m/z region. The fair vote, which ranked the cut by matched share, was tried
and withdrawn (CI-exploris -0.2 %). It gave D6 only +2.8 % at 8 slices, far less than this loss. So
the rank order alone is probably not the cause. **Next measurement:** instrument pass 1 for a sample
of these precursors at DIA-NN's RT and 1/K0. Record whether each one passes the MS1 gate, how many
fragments it matches, and its rank against the cut. That tells which of the three stages drops them
before anything is changed.

## Holdout baselines against DIA-NN (graders 63886335, 63886336)

Same `pkb` binary as the tuned sets, graded the same way. This is a measurement, not a decision: it
only places the 20-slice count on data it was not chosen on.

| set | DIA-NN N (measured FDP) | andes 1 slice | andes 20 slices | wall DIA-NN / andes 20 | peak RSS DIA-NN / andes 20 |
|---|---|---|---|---|---|
| D9, alpha 0.005 | 43,850 (0.0016) | 45.4 % | **98.0 %** | 15 / 63 min | 26 / 57 GB |
| D9, alpha 0.01 | 47,737 (0.0026) | 45.4 % | **98.2 %** | | |
| D6h, alpha 0.005 | 17,665 (0.0007) | no match | no match | 19 / 75 min | 26 / 76 GB |

On D6h DIA-NN's measured FDP (0.0007 and 0.0012) lies below every FDP andes measured, so no matched
figure exists and none is extrapolated. At each tool's own alpha 0.01, andes 20 slices reports
22,651 at FDP 0.0103 and DIA-NN 19,743 at 0.0012. Those two numbers are not comparable.

## Results: D6, D6h, D9 (graders 63890371, 63890758 and the D6 grader from harvest-msd.sh)

One binary (`msd`, `48ee5b71`, sha256 `93e27fbe`). `msd-ms20-q0` reproduces `pkb-ms20-q0` exactly on
all three sets, at the same N and FDP at every alpha, so the new code changes nothing at a fixed
count. ms0 is interpolated along its own curve to ms20's paired FDP. A "no match" means ms0's
measured FDP there is lower than ms20's at every alpha, so no interpolation exists. It is not
extrapolated.

| set | slice spectra ms0 / ms20 | ms0 vs ms20 at alpha 0.005 | at alpha 0.01 | ms0 at DIA-NN's FDP | wall ms20 / ms0 | peak RSS ms20 / ms0 |
|---|---|---|---|---|---|---|
| D6 | about 1.09x | **+1.4 %** | no match (ms0 0.0094 vs 0.0100) | 78.2 / 75.9 % (ms20 73.4 / 72.3) | 71 / 76 min | 75 / 79 GB |
| D9 (holdout) | (see logs) | **+3.5 %** | no match (ms0 0.0087 vs 0.0094) | **99.9 / 101.8 %** (ms20 98.0 / 98.2) | 64 / 70 min | 56 / 63 GB |
| D6h (holdout) | about 1.12x | **-8.9 %** | **-3.1 %** | 66.0 % at 0.0012 | 74 / 78 min | 77 / 79 GB |

Against the predictions: D6 held (within 2 %). D9 held (at least level), and on that holdout andes now
matches DIA-NN at DIA-NN's own measured FDP. **D6h did not hold.** ms0 loses there at both matches,
and its measured FDP is higher (0.0063 against 0.0047 at alpha 0.005).

D6h has the same acquisition method as D6 and gets the same geometry (22 to 24 slices a window,
about 250 to 269k slice spectra per run on both). So +1.4 % on D6 and -8.9 % on D6h from the same
change points at the strict match being noisy at these entrapment counts, not at a real D6h
effect. That is a reading, not a result. The loss is past -0.3 %, so under the rule a second seed
runs before anything is concluded: `msd-ms0-q0-s7` 63893006 and `msd-ms20-q0-s7` 63893007 on D6h.
D1 and CI-diapasef are still running.

### D6h second seed (jobs 63893006, 63893007, grader 63905108): the loss was seed noise

| D6h, decoy seed 7 | alpha 0.001 | alpha 0.005 | alpha 0.01 | wall / peak RSS |
|---|---|---|---|---|
| ms20 | 11,654 at FDP 0.0008 | 18,472 at 0.0049 | 21,854 at 0.0097 | 75 min / 75 GB |
| ms0 | 12,732 at FDP 0.0007 | 18,657 at 0.0041 | 21,921 at 0.0088 | 76 min / 80 GB |

With seed 7, ms0 reports more precursors at a lower measured FDP at every alpha. So it dominates
ms20, and at ms20's FDP for alpha 0.005 it is **+3.9 %**. ms20 itself moved 3.2 % between the two
seeds (19,073 against 18,472 at alpha 0.005). So the seed-42 reading of -8.9 % is the same size as
the seed spread at the strict match, and it is not a D6h effect. The rule used for the keep at 14
slices applies unchanged: the second seed did not lose, so D6h passes.

Prediction scorecard so far: D6 held, D9 held, D6h held on the second seed after failing on the first.

### What the code says about the short-peptide loss, and the measurement that decides it

The fragment index stores every singly charged b and y ion of a form (`by_ions_from_masses`):
`2 (n - 1)` ions, 16 for a 9-mer and 48 for a 25-mer. A spectrum keeps its `FRAGMENT_INDEX_TOP_K` =
100 best forms by vote count with at least `FRAGMENT_INDEX_MIN_MATCHED` = 3 matches, and then the 100
re-ranked rows are cut to `--top-n` for the PIN. A short peptide has fewer ions to match, so it is
exposed at three steps: the three-match floor, the top-100 vote cut, and the top-n re-rank. It is
exposed at a fourth as well, the MS1 gate, because short z = 2 precursors sit at low m/z where the
survey scan is crowded.

The fair vote only changed the order of the cut. It gave D6 +2.8 % at 8 slices, much less than the
loss measured here, so the order alone is not the cause. Which step drops these precursors is not
known yet, and nothing will be changed until it is measured:

- **Measurement:** take a sample of the `pass1_absent` DIA-NN precursors on one D6 run. For each, in
  the slice spectra at DIA-NN's RT and 1/K0, record four things: whether the MS1 gate accepts its
  m/z, how many fragments it matches, its vote rank against the top-100 cut, and its re-rank
  position against top-n.
- **Reading:** the step that drops most of them is the one to fix. The fix has to come from the data
  at that step, not from a new cut value.

## D1 (grader 64009656)

The measured sd is 0.0066 1/K0 on all three runs, close to the 0.0068 the probe read from the
middle of one run. That gives about 8.7 million slice spectra a run, against 3.0 million at 20 slices.

| D1 | ms20 | ms0 |
|---|---|---|
| alpha 0.005 | 85,316 at FDP 0.0048 | 90,172 at 0.0047 |
| alpha 0.01 | 91,431 at FDP 0.0094 | 96,385 at 0.0096 |
| ms0 at ms20's FDP | | **+5.7 %** (alpha 0.005), **+5.1 %** (alpha 0.01) |
| at DIA-NN's measured FDP | 112.4 / 117.4 % | **121.0 / 125.4 %** |
| wall | 185 min | 316 min (+71 %) |
| peak RSS | 155 GB | **317 GB** (+105 %) |
| CPU efficiency | 0.54 | 0.46 |

The prediction held at its low end: +5 to +12 % predicted, +5.1 to +5.7 % measured. The cost
prediction (wall +40 to +80 %, peak RSS 250 to 380 GB) also held. The memory is the problem the
prediction named: 317 GB of a 400 GB node. CI-diapasef, which has six runs of the same instrument
and method and needed 156 GB at 20 slices, is the next test of whether the rule fits on the node.

## Where pass 1 drops DIA-NN's precursors on D6 (trace job 64011442, tally job 64024846)

Diagnostic commit `10f2ffc2` (`ANDES_DIA_TRACE`, not for merge) on 20 slices. For the 15 ng run, each
precursor in `trace-D6-15ng.tsv` was followed through every slice spectrum inside DIA-NN's own
elution bounds whose window holds its mass (median 172 to 195 spectra per precursor). Script:
`scripts/trace_tally.py`, output `r96/trace-D6-15ng-tally.txt`.

| 15 ng D6 | absent (DIA-NN only, n 9,085) | both (n 15,864) |
|---|---|---|
| no spectrum in its bounds holds its mass | 0 % | 0 % |
| the MS1 gate never accepted it | 6.2 % | 0.4 % |
| gated, never in the vote cut's kept list | **51.6 %** | 2.1 % |
| kept by the vote cut at least once, lost later | **42.2 %** | (97.5 % kept and found) |

By length, the vote-cut loss of the absent set is 61 % at 7 to 8 residues and 44 to 52 % above.

What this does and does not show:

- The MS1 gate is a small part of the loss (6 %). It is not the lever.
- About half of the loss is the vote cut. The trace cannot yet say whether such a precursor had
  fewer than 3 fragment matches or ranked below the 100 kept forms: almost every gated spectrum
  kept a full list of 100, so the "list not full" case never happened. A second trace (below)
  records the precursor's votes, its rank key and the key of the worst kept form.
- The other 42 % were candidates in at least one spectrum but never reached the pass-1 PIN. The
  top-n PSM queue is the step between the two. That trace is not built yet.
- The vote cut ranks by raw matched-fragment count plus an RT penalty that is never positive
  (`rt_key` in `fragments/index.rs`). A raw count grows with the number of fragments a peptide
  has, so this is consistent with short peptides losing the rank. It is a hypothesis until the
  second trace gives the votes.

## Where ms0's memory goes (profile job 64019277, one D1 run)

The first D1 run of the ms0 arm, rerun alone with the arm's own command line and binary (`msd`,
sha256 `93e27fbe`), RSS sampled every 20 s. Files: `r96/memprof-ms0-D1/rss.tsv` and `stages.txt`.
The peak, 315.5 GB, matches the arm's 317 GB, so one run sets the arm's peak (runs go one after another).

| time | RSS | stage (from the search log) |
|---|---|---|
| 0 to 60 s | 102 GB | 8.74 M slice spectra loaded |
| 60 to 2,285 s | 102 to 290 GB, linear | scoring: PSM rows accumulate |
| 2,285 to 2,364 s | **315.5 GB (peak)** | search ends, pass-1 PIN written (518.6 M rows) |
| 2,404 s | 125 GB | after the PIN write |
| 2,500 to 3,780 s | up to 212 GB | RT/MS2 prediction and pool scores on all 518.6 M rows |
| 3,781 s | | `dia: kept 57,374,889 of 518,603,062 PIN rows` |
| 3,850 s to end | 44 to 152 GB | Percolator, pass 2, output |

What this shows:

- Memory grows with slice spectra times PSM rows per spectrum (about 86 rows for each spectrum
  with a PSM), about 370 bytes a row. Peaks per spectrum are not the cost.
- 89 % of the rows held at the peak are dropped at 3,781 s. Holding them is the memory cost of
  measured slicing. A row filter that acts while the search streams would cut the peak. The
  filter needs the pool scores, which are trained on all rows, so this is a design question, not
  a one-line change. Nothing is changed yet.

### Second trace: the vote cut is a rank loss, not a floor loss (job 64026953)

Diagnostic commit `9b6900c6` (binary `msdtr2`, sha256 `b940bd3b`), the 15 ng run only, 20 slices.
Each traced line now has the precursor's matched-fragment votes, its rank key, and the key of
the worst form the cut kept. Script `scripts/trace_tally2.py`, output `r96/trace2-D6-15ng-tally.txt`.

| gated at least once | absent (n 8,521) | both (n 15,799) |
|---|---|---|
| fewer than 3 matches in every gated spectrum | 0.4 % | 0.0 % |
| 3 or more matches, below the cut everywhere | **54.6 %** | 2.1 % |
| kept by the cut at least once | 45.0 % | 97.9 % |
| median best votes, never kept / kept | 17 / 19 | 18 / 21 |
| median best key minus the cut (never kept) | -2.00 | -1.65 |

By length, the rank loss of the absent set is 64 % at 7 to 8 residues and 47 to 56 % above.

**The earlier reading was wrong in part.** The funnel pointed at short peptides, and the first
trace section above names the 3-match floor and "length" as the suspects. The measurement says:

- The floor is not the cause (0.4 %).
- Length is a small part of it (64 % against about 50 %).
- The cause is that raw vote counts saturate. The precursors DIA-NN finds and andes never keeps
  match a median of 17 fragments, and they miss the cut by 2 votes, because 100 other forms in the
  same slice spectrum match 19 or more. A raw count cannot tell a true match of 17 out of about 28
  possible fragments from a chance match of 19 out of about 90.

This points at ranking the cut by how unlikely a form's matches are by chance, given the number
of fragments the form has and the spectrum's own peak density (a binomial tail, as in Andromeda
and MS Amanda). Both inputs are measured per form and per spectrum, so the rank needs no fitted
constant. Not built yet. The next step is to check it offline against these traced precursors
before writing code.

### Third check: the per-scan re-rank (analysis job 64027092)

The trace job hard-linked the 15 ng PIN when the re-rank began (13.3 M pool rows, 157,549 slice
spectra, 101 columns), before it cut each scan to `--top-n` 10 by z(RawScore) + z(spectral angle)
+ an RT term (`rerank_pin`). Script `scripts/rerank_trace.py` recomputes the first two terms (the
RT term is left out). Output `r96/rerank-trace-D6-15ng.txt`.

| | absent (n 9,085) | both (n 15,864) |
|---|---|---|
| in the 100-row pool | 33.3 % | 98.6 % |
| in the PIN after the re-rank | 0 | 15,180 |
| pool members with a best in-scan rank of 10 or better, RT term left out | 21.5 % | 97.5 % |
| median best in-scan rank: combined / RawScore / spectral angle | 32 / 42 / 28 | 1 / 1 / 1 |

By length, the RawScore rank of the absent pool members is about 50 at 7 to 10 residues and 25
at 16 or more. Their spectral angle rank is 23 to 35 at every length.

The full pass-1 account of the 9,085 precursors DIA-NN finds and andes does not nominate:

| step | precursors | share of 9,085 |
|---|---|---|
| MS1 gate never passes | 564 | 6 % |
| vote cut: fewer than 3 matches | 34 | 0.4 % |
| vote cut: enough matches, outranked by 100 forms with more raw votes | 4,652 | 51 % |
| kept by the vote cut, not in the scored pool | 814 | 9 % |
| in the pool, ranked about 30th of 100 in their scans, cut to 10 | 3,021 | 33 % |

The vote cut is the largest step, and its cause is measured (saturated raw votes). It is the first
thing to change.

## Vote evidence instead of raw votes: predictions, written before any arm ran

Branch `exp/dia-vote-surprise`, off `48ee5b71` (the `msd` binary) plus the DOCS.md regeneration,
so each arm pairs with an `msd` arm and one change between them. For `--dia` only, the vote cut
ranks each form by `-ln P(X >= votes)`, `X ~ Poisson(mu)`, plus the same RT term as before:

- `mu = n * share * per_ion`. `n` is the form's indexed b/y ions (counted when the index is built).
  `share` is the overlap of 0 to the form's mass with the spectrum's peak m/z span. `per_ion` is
  the spectrum's summed fragment-tolerance windows over that span, which is the expected number
  of peaks within tolerance of a random m/z. Each term is measured, and none is fitted.
- The RT term, `-0.5 z^2`, is a Gaussian log-density, so both terms are now in nats. Before, it
  was added to a raw count.
- The 3-match floor, the top 100 and the RT prior are unchanged. DDA is unchanged.

Arms: `vs` against `msd` at 0 slices (the `msd-ms0` arms exist) and at 1 slice (both arms new),
on D6, D9 and D6h first, then D1 and CI-diapasef.

| prediction | value |
|---|---|
| D6, ms0, precursors at matched FDP against `msd-ms0` | +3 to +10 % |
| D9, ms0 | +2 to +8 % |
| D6h, ms0 | +2 to +8 % |
| 1 slice (denser spectra, more saturation), each set | larger gain than at ms0, +5 to +15 % |
| D1 (already above DIA-NN) | +1 to +5 % |
| wall time | within +5 % |
| peak RSS | within +2 % (2 bytes a form in each chunk index) |
| 15 ng trace precursors (DIA-NN only) newly kept by the vote cut | at least a third of the 4,652 |

What would refute it: a gain below +1 % on D6 at ms0. That would mean the pool's re-rank, where
the missed precursors rank about 30th, takes back what the vote cut lets in. Or it would mean
that short forms with few ions, all matched by chance, flood the cut.

**Precedent, found after the predictions above were written.** This is not the first change to
the vote key. The length-fair vote (`exp/dia-fair-vote-default`, `fairvote-pr-draft.md`, README
line 12) ranked by matched share, votes over possible ions. It gave +1.4 to +4.2 % on the timsTOF
sets and PXD002952, but -0.2 % on CI-exploris and +43 % wall on PXD002952, so it did not ship. Two
consequences:

- The predicted +3 to +10 % on D6 is above what the nearest earlier change gave (+2.8 % on D6 at 8
  slices). The prediction stays as written. The gap between them is what the density term has to
  earn.
- The change applies to every `--dia` run, so the shipping test must include CI-exploris,
  CI-astral, SCIEX and PXD002952, not only the diaPASEF sets. The wall time must be checked on
  PXD002952, where the fair vote cost +43 %.

The two keys differ here: matched share ignores how dense the spectrum is, so 4 of 6 ions in a
crowded spectrum scores as well as 4 of 6 in a sparse one. The Poisson evidence of 4 of 6 is
close to 0 when chance alone gives each ion a vote about half the time.

## Vote evidence: first results (binary `vs`, sha256 `372d720e`, commit `9b7086cb`)

Arms 64028492 to 64028511, graded by `harvest-vs.sh`; JSONs in `r96/eval-vs/`, reader
`scripts/vsread.py`. Each cell is `vs` at the `msd` arm's own measured FDP, against `msd`.

| set | 0 slices (ms0), alpha 0.005 / 0.01 | 1 slice, alpha 0.005 | cost (wall, RSS) |
|---|---|---|---|
| D6 | **-3.8 % / -2.4 %** | **-3.7 %** | -1 to +7 %, -1 % |
| D9 | -2.7 % / -1.4 % | +4.2 % (+4.6 % at 0.001) | -5 to 0 %, +2 to +9 % |
| D6h | +1.3 % / (no match) | +1.7 % | +4 to +8 %, +4 to +5 % |
| D8a | not run: its input `evshare-20261126/...A1_1_7546.d` no longer exists | | |

**The prediction is refuted.** It said +3 to +10 % on D6 at ms0, and D6 is -3.8 %. The reasoning
error is in the chance model, not in the trace. The trace showed that raw votes saturate. It did
not show that a uniform peak density over the whole span is the right chance rate. Peaks are far
denser at low m/z, where a short peptide's ions lie. So a uniform rate underestimates a short
form's chance votes and overstates its evidence. That is the opposite bias, not no bias. This is a
hypothesis until the pool check below measures it.

Before acting on the losses, as the benchmark rules require:

- seed-7 replicates of both arms on D6 and D9 at ms0, and of `vs` on D6h (`msd-ms0-q0-s7` exists);
- a pool check: the D6 15 ng run at 1 slice with both binaries, the PIN hard-linked before the
  re-rank, comparing the 100-row pools by peptide length and decoy share.

The change does not ship in this form: it loses on D6 at both slice settings.

## CI-diapasef, measured slicing (arms 63883060/61, harvester grader)

| CI-diapasef (6 runs) | ms20 | ms0 |
|---|---|---|
| alpha 0.005 | 79,425 at FDP 0.0048 | 86,058 at 0.0048 |
| ms0 at ms20's FDP | | **+8.3 %** (alpha 0.01: ms0's curve ends at FDP 0.0097, no match) |
| at DIA-NN's measured FDP | | 89.7 / 91.8 % of DIA-NN |
| wall | 422 min | 714 min (+69 %) |
| peak RSS | 156 GB | 317 GB (+103 %, 83 GB under the node) |
| CPU efficiency | 0.53 | 0.46 |

**Measured slicing against 20 slices, all sets:**

| set | ms0 vs ms20 | wall | peak RSS |
|---|---|---|---|
| D6 | +1.4 % | +5 to 12 % | +5 to 12 % |
| D9 (holdout) | +3.5 % | +5 to 12 % | +5 to 12 % |
| D6h (holdout) | seed 42: -8.9 %, seed 7: +3.9 % | +5 to 12 % | +5 to 12 % |
| D1 | +5.1 to +5.7 % | +71 % | +105 % (317 GB) |
| CI-diapasef | +8.3 % | +69 % | +103 % (317 GB) |

> **Warning (22:57 UTC):** on the new base (`main` `07e0db1d`), ms0 is level with ms20, not better:
> better on D6, level to slightly worse on D9 and D6h. See "New-base repeat results" below. The
> "about 3x" against 1 slice below is also wrong: the measured gain is 1.8 to 2.1x (+78 to +111 %).

Identifications: ms0 matches or beats ms20 everywhere except D6h at seed 42, which seed 7 reverses.
Cost: on the two sets with the widest mobility windows (D1, CI-diapasef), wall goes up 70 % and
memory doubles. Against the current default of 1 slice, ms0 is about 3x the identifications on these
sets. The memory profile shows that the doubling is the 100-row pass-1 pool held through the
search. So cutting that pool's memory is what makes ms0 affordable. The slice rule itself does
not need to change.

### Pool check (jobs 64085601 and 64086874)

The D6 15 ng run at 1 slice, `msd` and `vs` on the same node type. The PIN was hard-linked when the
per-scan re-rank began, which gives the whole 100-row pool. The `msd` half ran twice, because the
first try's 2 s poll missed that run's sub-second re-rank. Script `scripts/pool_compare.py`,
output `r96/pool-D6-15ng.txt`.

| pool | msd | vs |
|---|---|---|
| rows (scans) | 930,912 (10,645) | 930,290 (10,645) |
| decoy share | 0.486 | 0.488 |
| rows at 7 to 12 residues | 12.5 % | 14.7 % |
| rows at 21 to 30 residues | 47.1 % | 44.1 % |
| traced DIA-NN-only precursors with a target row | 517 of 9,085 | **624 (+21 %)** |
| traced found-by-both precursors with a target row | 5,237 of 15,864 | 5,166 (-71) |

**The flood hypothesis above is refuted too.** The pool moves a little towards short peptides, and
the decoy share at every length is unchanged within 0.01. The new rank does what the trace asked
for: it admits 21 % more of the precursors DIA-NN finds and andes misses. But that is 107
precursors out of 9,085. It also displaces 71 that both tools find, and the FDR-controlled
count goes down. At 1 slice, only 517 of the 9,085 reach the pool at all (against 3,021 at 20
slices). So at the default, the vote cut is not where most of them are lost.

Status: the vote-evidence rank does not ship. The seed-7 replicates (64085552 to 64085556) finish
the record.

## Ship branch confirmation (predictions written 19:50 UTC, before any result)

Branch `exp/dia-measured-slicing` (fork), commit `5d2cf6ca`, off bigbio `main` `07e0db1d`. That base
is 124 commits past the `msd` base `f196dc33`. Some of them can move DIA counts, for example
`b7fdc708` (the RT cross-fit fold is drawn by peptidoform) and `00aadab8` (rows not ranked first get
their own q-values). So both arms of the pair are built on the new base:

- `ship-msx-q0`: slot `ship` at `5d2cf6ca` (build 64088677). It has no slice flag, so the harness
  suffix `-msx` passes none.
- `main07-ms1-q0`: slot `main07` at `07e0db1d` (build 64088678), the current default of 1 slice.

The pair differs only by the ship commit. It runs on D6 and the D9 holdout, with seed 42, on identical
resources.

| prediction | basis |
|---|---|
| ship > main07 by more than +80 % at matched FDP (alpha 0.005 and 0.01), on D6 and D9 | on the old base, 1 slice reached 45 % of DIA-NN on D9 and ms0 about 101 % |
| ship within 3 % of `msd-ms0-q0` on the same set | the base commits do not change slicing or the vote |
| peak RSS about 1.2x main07 on D6 and D9 | the old-base profile: +5 to 12 % against ms20, narrow windows |

If the second line fails, the base moved the result, and the old-base holdout evidence must be
repeated on the new base before the change is proposed.

### Vote-evidence rank: Orbitrap, Astral and seed-7 results

Graded with `scripts/vsread.py`; JSONs in `r96/eval-vs/`.

| set | pair | alpha 0.001 | alpha 0.005 | alpha 0.01 | cost (wall, RSS) |
|---|---|---|---|---|---|
| CI-exploris (Orbitrap, no mobility) | 1 slice, seed 42 | +1.3 % | +0.8 % | no match (vs FDP below 0.0097 at every cut) | +0.4 %, -1.2 % |
| CI-astral | 1 slice, seed 42 | no match | +0.0 % | +0.1 % | -1.5 %, +1.0 % |
| D6 | 0 slices, **seed 7** | no match | **-2.4 %** | no match | +1.9 %, +0.8 % |
| D9 (holdout) | 0 slices, **seed 7** | +1.8 % | **-1.0 %** | **-0.7 %** | -0.6 %, +0.3 % |
| D6h (holdout) | 0 slices, **seed 7** | no match | **-9.7 %** | **-2.7 %** | +6.5 %, +0.8 % |

The seed-7 replicates repeat the seed-42 loss at 0 slices (seed 42: D6 -3.8 / -2.4 %, D9 -2.7 / -1.4 %).
On D6h, seed 42 gave +1.3 % and seed 7 gives -9.7 / -2.7 %. The -9.7 % is at a low-FDP point (0.0041)
where the msd curve steps, so the size is uncertain, but the sign matches the other sets.
The loss is a real effect, not seed noise. On data without a mobility dimension the rule is flat
to slightly positive. The decision stands: the vote-evidence rank does not ship. PXD002952 is still
pending and will be added, but it cannot reverse a loss repeated on two seeds on three diaPASEF sets.

### Ship confirmation results (graders 64099651 D9, 64100215 D6; arms 64090661 to 64090671)

JSONs in `r96/eval-ship/`, read with `scripts/vsread.py`. Seed 42, identical resources.

| set | ship vs main07 (same base), alpha 0.005 | ship / main07 share of DIA-NN at DIA-NN's FDPs | ship vs old-base `msd-ms0-q0` | wall ship / main07 | peak RSS ship / main07 |
|---|---|---|---|---|---|
| D6 | **+77.8 %** | 79.1 / 45.8 %, 75.5 / 43.3 % | -4.2 % (alpha 0.005); +1.2 / -0.5 % at DIA-NN's FDPs | 75 / 24 min | 78 / 17 GB |
| D9 (holdout) | **+111.3 %** (alpha 0.001: +128.1 %) | 95.5 / 42.0 %, 98.4 / 43.9 % | -2.1 % (alpha 0.005), -4.7 % (alpha 0.001) | 68 / 32 min | 63 / 22 GB |

Against the predictions:

- ship > main07 by more than +80 %: **met on D9, narrowly missed on D6 (+77.8 %)**. The gain over the
  current default is large on both sets.
- ship within 3 % of `msd-ms0-q0`: **missed** at some points (D6 -4.2 % at alpha 0.005, D9 -4.7 % at
  alpha 0.001), met at others. At 1 slice the base alone moves D9 by -7.9 % at alpha 0.001 and +1.5 %
  at 0.005 (main07 against `msd-ms1-q0`), and D6 by +1.2 / -0.5 %. So at least part of the shift is the
  base, not the slicing.
- peak RSS about 1.2x main07: **wrong, 2.9x to 4.6x.** Reasoning error: I took the +5 to 12 % RSS of
  ms0 against 20 slices and applied it to 1 slice. Against 1 slice, slicing multiplies the spectra and
  the pool rows, so the memory grows with them.

By the rule written with the predictions, the old-base evidence is repeated on the new base before the
change is proposed. Next: the D6h holdout pair (`ship-msx-q0`, `main07-ms1-q0`) and `main07-ms20-q0` on
D6, D9 and D6h, so the measured rule is checked against the count it replaced on the new base too.

Predictions for the new-base repeat (written 21:27 UTC, before submission):

| prediction | basis |
|---|---|
| ship vs `main07-ms20-q0` at matched FDP: +0 to +5 % on D6 and D9 | old base: ms0 vs ms20 was +1.4 % (D6), +3.5 % (D9) |
| D6h: ship vs main07-ms20 within -9 to +4 %, sign not predicted | old base: seed 42 -8.9 %, seed 7 +3.9 % |
| D6h: ship vs main07 (1 slice) above +50 % | D6 and D9 on the new base: +78 and +111 % |
| peak RSS ship / main07-ms20: 1.05 to 1.15 | old base, narrow-window sets |

### Scoping the memory cut (no code changed)

What a pool row is: `search::PsmMatch`, about 350 bytes (the 260-byte `PsmFeatures`: 48 f32, 14 u32 and a
few small fields; plus the candidate list, scores and options). That matches the measured 362 bytes
a row on D1 ((290 - 102) GB / 518.6 M rows).

Three options, checked against the code on `5d2cf6ca`:

| option | effect on results | memory effect on D1 | why |
|---|---|---|---|
| compact DIA row (drop features DIA never fills) | none | about -14 % of row memory | only about 12 of the 63 features are constant on a DIA run (the p1_ columns of the D6 ship PIN: isolation efficiency, precursor KL and SNR, refinement and variant flags); the rest vary and are PIN columns |
| cut rows while the search streams | changes the kept rows | large | not exact: the re-rank key is z(RawScore) + z(predicted MS2 angle) + an RT term, and the MS2 angle is predicted only after the PIN is written. The RT term has no lower bound, so no streaming rule can prove a row will be cut |
| spill finished queues to disk in the search, stream them back at the PIN stage | none | peak 315 to about 212 GB (the next stage, prediction and pool scores on all rows, then sets the peak) | about eight consumers take `&queues` after the search (RT features per run, provenance, `write_pin`, true charges, `RunStatistics`, fact rows, the predictor passes). The RT features per run need a fit over the run, so the spill needs two reads |

So the only exact cut that matters is the spill. It also needs the prediction stage to stream, to get
below about 200 GB. That is a refactor of the pass-1 output stage, not a parameter. No code is changed
until the new-base repeat is read.

### Vote-evidence rank on SCIEX PXD002952 (grader 64102214)

| set | pair | alpha 0.001 | alpha 0.005 | alpha 0.01 | cost (wall, RSS) |
|---|---|---|---|---|---|
| PXD002952 (SCIEX, no mobility) | 1 slice, seed 42 | **+7.2 %** | **+8.4 %** | no match | +9.1 %, +18.6 % |

This is the largest gain of the rule on any set, and it is on data without a mobility dimension, as
are the flat or small gains on CI-exploris (+0.8 %) and CI-astral (+0.0 %). On every diaPASEF set
it loses on two seeds. So the measurement splits by data type, not by chance. The rule still does not
ship: turning it on only for data without mobility would be a switch chosen on these sets.

What this suggests, not yet tested: the uniform per-ion chance rate is a worse model of a sliced
diaPASEF spectrum (few peaks, concentrated at low m/z) than of a whole SWATH window. A chance rate
measured per m/z bin from each spectrum would then help on diaPASEF and keep the SCIEX gain. That
is the next test of this idea, with a seed-7 SCIEX replicate before any claim about the +8 %.

### New-base repeat results (graders 64109795 D9, 64112244 D6, 64115590 D6h; arms 64100612 to 64100626)

JSONs `r96/eval-ship/ship2-*.json`, read with `scripts/vsread.py`. Seed 42, identical resources. All arms
on bigbio `main` `07e0db1d`, ship at `5d2cf6ca`.

**Ship against the current default (1 slice):**

| set | ship vs main07-ms1, alpha 0.005 | share of DIA-NN, ship / main07 | wall ship / main07 | peak RSS ship / main07 |
|---|---|---|---|---|
| D6 | +77.8 % | 79.1 / 45.8 % | 75 / 24 min | 78 / 17 GB |
| D9 (holdout) | +111.3 % | 95.5 / 42.0 % | 68 / 32 min | 63 / 22 GB |
| D6h (holdout) | **+79.0 %** | 64.8 / 41.8 % (at DIA-NN FDP 0.0012) | 77 / 25 min | 78 / 16 GB |

**Ship against 20 slices (the count it replaces), same base:**

| set | alpha 0.001 | alpha 0.005 | alpha 0.01 | at DIA-NN's FDPs (ship / ms20 share) | cost (wall, RSS) |
|---|---|---|---|---|---|
| D6 | +8.3 % | +0.3 % | no match | 79.1 / 73.7 %, 75.5 / 71.6 % | +2.2 %, +6.3 % |
| D9 (holdout) | no match | +0.8 % | no match | 95.5 / 100.4 %, 98.4 / 100.5 % | +7.7 %, +11.8 % |
| D6h (holdout) | no match | **-3.3 %** | **-2.6 %** | 64.8 / 65.0 % | +5.6 %, +2.7 % |

Against the predictions:

- ship vs ms20 +0 to +5 % on D6 and D9: **met at alpha 0.005** (+0.3, +0.8 %). At the lower FDPs it
  splits: D6 is better (+8.3 %, +5 to 7 % at DIA-NN's FDPs), D9 is worse (-2.1 to -4.9 % at DIA-NN's
  FDPs).
- D6h within -9 to +4 %: **met** (-3.3 / -2.6 %, one seed). D6h moved by 13 points between seeds on
  the old base, so this is not yet a measured loss.
- D6h ship vs main07 above +50 %: **met** (+79.0 %).
- RSS ship / ms20 1.05 to 1.15: **met** (1.03 to 1.12).

What this shows, stated plainly:

1. Against the default that `main` ships (1 slice), measured slicing is +78 to +111 % on all three
   sets, two of them holdouts. This part of the claim is robust.
2. Against the best fixed count found (20, which was never a `main` default and was picked on these
   sets), measured slicing is level on the new base: better on D6, level to slightly worse on D9 and
   D6h. The old-base claim that ms0 beats ms20 everywhere does not repeat on the new base. It is
   withdrawn. The text above it stays, with this correction.
3. So the case for the change is: the gain of a well-chosen slice count, without a count to choose.
   It is not a gain over that count.
4. The cost is memory. Against 1 slice, peak RSS is 3 to 5x (17 to 78 GB here; D1 and CI-diapasef
   reach 317 GB on a 400 GB node). The exact fix scoped above (spill the pass-1 queues) is a refactor.

Prediction for the SCIEX seed-7 replicate (written 22:59 UTC, before submission): `vs-ms1-q0-s7` against
`msd-ms1-q0-s7` on PXD002952 is +3 to +10 % at alpha 0.005. Slots `msd` (`48ee5b71`) and `vs`
(`9b7086cb`, the same code as `7f4443dd` without the test-only attribute).

### Spill design, traced in the code (branch point `5d2cf6ca`; no code written)

The exact memory cut keeps every result byte-identical: spill each search chunk's PSM queues to
local disk, and stream them back at the PIN stage. Traced in the code, it needs these changes:

| site | what it does with the queues | change needed |
|---|---|---|
| `search/files.rs` (5 `all_queues.extend` sites; DIA uses `score_mass_ordered`, chunks of at most 20,000 spectra, 437 on D1) | holds every chunk's queues | write the chunk to the spill, keep an empty queue |
| `post_search` (mono correction, chemistry pass, PSM count) | reads or changes queues | skip for DIA, or run per chunk |
| `pin_tables` | remaps candidates in place | per chunk while streaming |
| `output::populate_rt_features_per_run` | run-wide fit from rank-1 target anchors, then per-row features | split into a fit pass (anchors and RT span from a first read) and an apply pass |
| `populate_provenance_features`, `write_pin` rows, `collect_true_charges`, `fact_rows` | per queue | call per chunk; the PIN header and SpecId check come first (the check needs only which spectra emit rows) |
| `RunStatistics::compute` | aggregates over all queues | add a merge of per-chunk statistics |

- **Codec:** there is no binary serializer in the workspace. A field-by-field codec with an exhaustive
  destructure (so a new field breaks the build) avoids a new dependency.
- **Scope:** only the `fact_rows` path, which the DIA bench configuration takes. After it, `queues` are
  dropped and the compact fact rows are used, so nothing is restored.
- **Expected peak on D1:** 315 GB down to about 219 GB. The prediction stage (`add_to_pin` of the RT
  and MS2 predictors on all 518.6 M PIN rows) then sets the peak, at 2,805 s in the profile. Getting
  near the 155 GB of 1 slice needs that stage to stream as well.
- **Size:** a structural change across the search-to-PIN pipeline, several days with verification
  (byte-identical PIN on a small DIA set, then RSS on D6 and D1).

## m/z-binned chance rate for the vote-evidence rank (predictions written 23:14 UTC, before any run)

Branch `exp/dia-vote-surprise-mz`, commit `b7a2a2d7` (off `7f4443dd`). The vote-evidence mu was the
spectrum's uniform chance rate times the share of 0..mass inside the peak span times the form's ions.
Now the rate is measured per spectrum as piecewise constant over sqrt(n) bins that each hold an equal
number of voting peaks, and mu is the form's ions per m/z times that rate integrated from 0 to the
form's mass. The spectrum's total chance mass is unchanged. With fewer than four voting peaks (one
bin) mu equals the old one (unit test). The sqrt(n) bin count is the standard histogram rule, not
fitted on any set.

Arms (seed 42, identical resources, slot `vsmz`): `vsmz-ms0-q0` on D6, D9 and D6h, against `msd-ms0-q0`
and `vs-ms0-q0`; `vsmz-ms1-q0` on PXD002952, against `msd-ms1-q0` and `vs-ms1-q0`.

| prediction | basis |
|---|---|
| diaPASEF (D6, D9, D6h): vsmz > vs at matched FDP, by +1 to +4 % | the refuted rule lost 1 to 4 %; if the uniform rate was the error, a measured density recovers it |
| diaPASEF: vsmz vs msd between -1 and +3 % | the rank then stops penalising short forms in dense low-m/z regions, and keeps its long-form benefit |
| PXD002952: vsmz vs msd +4 to +10 % | SCIEX windows are dense over the whole m/z range, so the bins change little |
| wall within +5 % of vs | one sort and one binary search per spectrum |

If vsmz does not beat vs on diaPASEF, the uniform-rate explanation is refuted too.

## Exact pool spill: predictions for the cluster pair (written 00:00 UTC 2 Jan, before any cluster run)

Branch `exp/dia-pool-spill` (off the ship commit `5d2cf6ca`). The search writes each finished chunk
of pass-1 PSM queues to one scratch file and keeps an empty queue. The PIN stage reads the file twice:
first the per-run RT tallies and which spectra emit rows, then per chunk the RT fit, provenance
features, PIN rows, true charges, run statistics and fact rows. It engages only on the `fact_rows`
path (DIA, pooled, no quant collector, chemistry, `--localize`, parquet, TSV or site claims). A DIA
run whose only quant flag is `--quant-dir` has no quant collector (`QuantSettings::from_cli`), so the
bench configuration takes this path.

The first local test showed a gap in the design: site evidence (the diagnostic-ion and neutral-loss
marks of variable mods such as Oxidation) is set on every PSM, not only with site claims, so a
codec that refused it failed on the first chunk. The spill now stores it, with each mark's
modification written as an index into a table of the records seen.

Arms: `shiplt-msx-q0` (slot `ship`) and `spill-msx-q0` (slot `spill`), both `LOCALTMP=1` (scratch on
the node's local disk, so the about 190 GB D1 spill file does not go to NFS), on D6 and D1.

| prediction | basis |
|---|---|
| PIN files byte-identical between the arms, on both sets; so the graded results are the same | the codec keeps every field by its bits and each queue's heap order |
| D1 peak RSS 315 GB down to 205 to 230 GB | the profile: the search grows 102 to 290 GB from PSM rows, and the prediction stage then peaks at about 212 GB |
| D6 peak RSS 78 GB down by 20 to 45 % | same mechanism; no D6 memory profile, so this range is wide |
| wall within +5 % on both sets | the write overlaps the search; two reads of the file on local disk |
| `shiplt` PINs byte-identical to the stored `ship-msx-q0` D6 PINs | `--temp-dir` holds only scratch files |

If the PINs differ, the spill does not ship, whatever the memory.

### Spill: local check and cluster jobs

- **Local, pooled (Astral slice fixture, `--dia --predict rt,ms2`, 8 threads):** the spill engaged
  (`kept: pass-1 PSM queues spill to ...`), and the PIN is byte-identical to the ship build's
  (1,501 lines, sha256 `a46d8230e1f983e7`). The pass-2 parquet is byte-identical. The statistics log
  differs only in paths, command line and stage timings. The scratch file is removed at exit. Limit:
  this slice has only 5 RT anchors, so the RT fit is not exercised here. The two arms overlapped on
  one machine, so their wall times are not compared. RSS 460 MB (ship) and 435 MB (spill).
- **Branch commit:** `cbe13bc341f15f6c0d219d22e3065cfac1fb498a` on fork `exp/dia-pool-spill`.
- **Cluster:** build 64128089 (slot `spill`, `WARM=ship`). Arms, all `LOCALTMP=1` (harness
  `f3585e50`): `shiplt-msx-q0` D6 64129736 and D1 64129738 (slot `ship`, `5d2cf6ca`);
  `spill-msx-q0` D6 64129737 and D1 64129740. PIN comparison: `spillcmp.sbatch` (`8f0495d1`),
  output `r96/eval/spillcmp-<DS>.txt`.

### Spill: D6 result (jobs 64129736 and 64129737, compare job 64141885)

| | `shiplt-msx-q0` | `spill-msx-q0` |
|---|---|---|
| PINs (4 per-run + 4 study), byte comparison | | **16 of 16 identical** (spill against shiplt, and shiplt against the stored `ship-msx-q0`) |
| spill engaged | | yes, in all 4 runs (`kept: pass-1 PSM queues spill to /tmp/b96m-64129737/t/...`) |
| wall | 1:16:18 | 1:15:58 (-0.4 %) |
| CPU | 3,644 % | 3,653 % |
| peak RSS, whole arm | 81.6 GB | 81.2 GB (-0.5 %) |
| run 4201 (largest), search stage peak | 23.9 GB | 20.2 GB (-16 %) |
| run 4201, PIN stage peak (prediction and pool scores) | 33.5 GB | 33.5 GB |

- **Exact:** confirmed on D6. The `--temp-dir` check also holds (`shiplt` equals `ship-msx-q0`).
- **Prediction wrong:** I predicted the D6 arm peak would drop 20 to 45 %. It dropped 0.5 %.
  **Reasoning error:** I took the shape of the D1 profile (the search's pool sets the peak) and
  applied it to D6 without checking which process sets D6's peak. On D6 the pool is small (5.7 to
  14.4 M pass-1 rows a run, against 518.6 M on D1). Each search process peaks at 33.5 GB or less,
  in its PIN stage, and the arm's 81 GB peak comes from a later process in the job (quant extract
  or finalize), which the spill does not touch. The spill cut the search stage's own peak by 16 %.
- The D1 pair decides the spill, because on D1 the search process sets the peak.

### m/z-binned chance rate: diaPASEF results (seed 42; arms 64124787, 64124789, 64124790)

Matched paired entrapment FDP, from `vsread.py` on `vsmz-<DS>.json`; the two numbers are at the
base arm's FDP for alpha 0.005 and 0.01 ("no match" where the other curve does not reach that FDP).

| set | vsmz vs vs | vsmz vs msd | vs vs msd (same grading) | vsmz cost vs msd (wall, RSS) |
|---|---|---|---|---|
| D6 | -3.0 / -2.3 % | -7.2 / -4.6 % | -3.8 / -2.4 % | +1.9 %, +0.2 % |
| D9 (holdout) | +0.7 % / no match | -1.1 % / no match (-4.0 % at alpha 0.001) | -2.7 / -1.4 % | +0.3 %, -0.1 % |
| D6h (holdout) | -2.6 / -0.5 % | +0.9 % / no match (+2.4 % at alpha 0.001) | +1.3 % / no match | +3.5 %, +1.3 % |

- **Prediction "vsmz > vs by +1 to +4 % on diaPASEF": refuted.** It is lower on D6 and D6h, and
  +0.7 % on D9.
- **Prediction "vsmz vs msd between -1 and +3 %": refuted on D6 (-7.2 %) and D9 (-4.0 % at alpha
  0.001).**
- So the uniform chance rate was not why the vote-evidence rank loses on diaPASEF. The written test
  ("if vsmz does not beat vs on diaPASEF, the uniform-rate explanation is refuted too") has failed.
- **Seed noise:** on D6h, `vs` against `msd` is +1.3 % at seed 42 here and was -9.7 / -2.7 % at
  seed 7. Single-seed differences of a few percent on D6h are inside that spread.
- Nothing ships from this. The SCIEX arm (64124791) is still running.

### Spill: branch tip after the structure checks

`06e7bf050602e1cc572ab9b2b5ebcb10534c06fb` (fork `exp/dia-pool-spill`) follows the measured
`cbe13bc3`. It only moves code, to keep `search::run` and `write_pin_and_rescore` under the
250-line structure budget, and replaces one `expect` in the spill reader with `split_first_chunk`.
Checks on it: clippy clean, all andes test targets pass (`--no-fail-fast`, 1,468 tests, 0
failures, 1,271 in the bin), and the pooled fixture PIN and pass-2 parquet are byte-identical to
the ship build's again. The cluster numbers above and below are from `cbe13bc3`.

### Where the ship's D6 memory goes (profile job 64148222, `jobprof.sbatch`)

The stored `shiplt-msx-q0` D6 job, rerun with its own script and binary, summed andes RSS and the
running step sampled every 10 s (`r96/jobprof-shiplt-D6/rss.tsv`). The rerun's whole-job peak is
83.2 GB (the arm's was 81.6 GB).

| step | peak RSS | when |
|---|---|---|
| search (4 runs, one after another) | 33.0 GB | 1,174 s |
| quant extract | 37.9 GB | 1,926 s |
| **quant finalize** | **79.1 GB** | 3,942 s: learned-score round 0 of the third run's pass-2 table |

The finalize logs of the stored arms show why:

| | `main07-ms1-q0` (1 slice) | `ship-msx-q0` (measured) | ratio |
|---|---|---|---|
| cross-run keys over 4 runs | 8,045,320 | 47,090,436 | 5.9x |
| pass-2 table rows per run (own and transferred nominees) | 2,011,330 | 11,772,609 | 5.9x |
| arm peak RSS | 17.9 GB | 82.1 GB | 4.6x |
| arm wall | 24:20 | 1:15:09 | 3.1x |

- With cross-run transfer, every run's pass-2 table holds the nominees of all runs. The per-scan
  cut keeps 10 rows a scan, and measured slicing makes many more (slice) scans, so the nominee union
  grows 5.9x. Finalize trains the learned score on that table, and that sets the D6 peak.
- So on D6 the memory and most of the wall cost of measured slicing are in the pass-2 table, not in
  the pass-1 pool. The exact spill cannot touch them. An exact cut there would need the learned-score
  training to stream or spill its table; any cut to the nominee count changes results and needs the
  usual benchmark.

### The finalize peak is the finished runs' rescoring maps (profile 64148222); predictions (written 04:15 UTC, before any code)

The finalize RSS, aligned with its log: each run's peak is its learned-score round 0, and the peaks
rise by about 10 GB a run: 48, 59, 70 and 79 GB. The floor between runs rises the same way. The loop
keeps each finished run's Percolator results, a `HashMap<String, PercolatorPsm>` of all 11.77 M
precursors (three strings and four floats a row, and a fourth string as the key), for protein
inference at the end. Inference itself, with all four runs' maps, peaks at only about 50 GB.

`study.pg.parquet` of two runs of the same binary (`shiplt-msx-q0` and `ship-msx-q0`, pgcmp job
64156093) differs only in its `creation_date` and `uuid` metadata; the table is identical as
written, row order included. So the study's output does not depend on hash-map order.

Change (exact, no new flag): the loop writes each finished run's target and decoy maps, with the
same `run<TAB>id` keys, field by field (floats as bits) to one scratch file in the study's spill
directory, and reads them back after the last run, before protein inference.

| prediction | basis |
|---|---|
| `study.pg.parquet` and `study.dia_quant.parquet` tables identical to `shiplt`'s (pgcmp; metadata aside); all PINs identical | same maps, same insertion order |
| D6 arm peak RSS 81.6 GB down to 48 to 56 GB | run 4's peak without the 3 held runs (about 79 - 3 x 10) and inference at about 50 GB |
| D6 wall within +3 % | writes and reads about 4 x 3 GB |
| the same cut on D9 and D6h (multi-run studies, finalize-bound) | same mechanism |

### Study spill: commit and jobs

Branch `exp/dia-study-spill` (fork), commit `f4c6b653b2326315a5e80e06a5141da718909365`, off the ship
commit `5d2cf6ca` (so it pairs with `ship-msx-q0` as a single change). New module
`dia/study/held.rs` (`HeldPsms`: `create`, `push`, `into_maps`; exhaustive destructure of
`PercolatorPsm`, floats as bits; the scratch file goes with it). Clippy clean; its test and the
structure test pass. Build 64157460 (slot `studysp`, `WARM=ship`). Arms `studysp-msx-q0`, without
`LOCALTMP`, like the stored `ship-msx-q0` arms: D6 64157461, D9 64157466, D6h 64157467. Checks:
`spillcmp` (PINs) and `cmp` of `study.dia_quant.parquet`, `pgcmp` of `study.pg.parquet`, against
`ship-msx-q0`.

### Vote-evidence rank on SCIEX, seed 7 (arms 64118212 and 64118213)

| | `msd-ms1-q0-s7` | `vs-ms1-q0-s7` |
|---|---|---|
| precursors at alpha 0.005 (FDP) | 44,371 (0.0048) | 48,118 (0.0043) |
| at the msd arm's FDP 0.0048 | | 48,485: **+9.3 %** |
| alpha 0.001 and 0.01 | | no matched point (the vs curve does not reach those FDPs) |
| wall, RSS, CPU efficiency | 269 min, 64 GB, 0.33 | 331 min (+23.1 %), 77 GB (+21.8 %), 0.32 |

- **Prediction (+3 to +10 %): held.** Seed 42 gave +7.2 / +8.4 %, so the SCIEX gain repeats on a
  second seed.
- The cost is higher at this seed: +23 % wall and +22 % RSS, against +9.1 % and +18.6 % at seed 42.
- The rank still loses on diaPASEF (D6 -2.4 %, D9 -1.0 / -0.7 %, D6h -9.7 / -2.7 % at seed 7), and
  the m/z-binned chance rate did not fix that. So it does not ship as a general rule. A rule limited
  to data without a mobility dimension would need its own holdout there first (the CI Exploris and
  Astral sets gave +1.3 / +0.8 % and +0.0 / +0.1 %).

### m/z-binned chance rate: SCIEX result (arm 64124791)

| pair on PXD002952 (seed 42) | alpha 0.001 | alpha 0.005 | alpha 0.01 | wall, RSS |
|---|---|---|---|---|
| vsmz vs msd | +9.8 % | +8.6 % | no match | +25.1 %, +21.5 % |
| vsmz vs vs | +2.6 % | -0.3 % | +0.2 % | +14.6 %, +2.4 % |

- **Prediction "vsmz vs msd +4 to +10 %": held** (+8.6 to +9.8 %).
- **Prediction "wall within +5 % of vs": wrong** (+14.6 %). One sort and one binary search per
  spectrum should not cost that; single-arm wall on a shared cluster varies, so this needs a repeat
  before it is read as the method's cost.
- vsmz is not better than vs on SCIEX either (within -0.3 to +2.6 %), and it is worse on diaPASEF.
  So vsmz is closed: it does not ship.

### Spill: D1 result (jobs 64129738 and 64129740, compare job 64169017)

| | `shiplt-msx-q0` | `spill-msx-q0` |
|---|---|---|
| PINs (3 per-run + 3 study), byte comparison | | **6 of 6 identical** |
| peak RSS, whole arm | 336.6 GB | **221.1 GB (-34.3 %)** |
| wall | 5:12:05 | 5:25:22 (+4.3 %) |
| CPU | 4,381 % | 4,293 % |

Per-stage peaks from each run's statistics log (process peak so far):

| run | stage | shiplt | spill |
|---|---|---|---|
| Condition A | search | 293.5 GB (2,326 s) | 103.3 GB (2,529 s) |
| Condition A | PIN (prediction, pool scores) | 319.6 GB (1,670 s) | 210.9 GB (1,745 s) |
| Condition B | search | 294.6 GB (2,354 s) | 103.7 GB (2,524 s) |
| Condition B | PIN | 321.0 GB (1,598 s) | 210.6 GB (1,828 s) |
| Ecoli | search | 177.0 GB (1,500 s) | 65.7 GB (1,664 s) |
| Ecoli | PIN | 191.1 GB (954 s) | 131.3 GB (1,108 s) |

- **Exact:** confirmed on D1, as on D6 and the local fixture.
- **Prediction "D1 peak 315 GB down to 205 to 230 GB": held** (221.1 GB; the shiplt arm itself
  peaked at 336.6 GB, above the 315.5 GB profile).
- **Prediction "wall within +5 %": held on D1** (+4.3 %). The search stage is 7 to 11 % slower (the
  write, and two reads at the PIN stage); the rescore stage is not slower.
- The search stage's peak fell 63 to 65 %. The PIN stage (RT and MS2 prediction and pool scores on
  all pass-1 rows) now sets the peak, as the design said. Getting lower needs that stage to stream.
- **Verdict:** the spill is exact and cuts the D1 peak by a third at +4 % wall. It does nothing for
  D6, whose peak is in finalize (see the study spill).

### Study spill: results (arms 64157461, 64157466, 64157467; against the stored `ship-msx-q0`)

| set | PINs identical | `dia_quant` table | protein group table (pgcmp) | peak RSS ship -> study spill | wall ship -> study spill | CPU |
|---|---|---|---|---|---|---|
| D6 | 8 of 8 | byte-identical | identical as written (3,212 rows) | 82.1 -> **58.7 GB (-28.6 %)** | 1:15:09 -> 1:16:59 (+2.4 %) | 3,709 -> 3,689 % |
| D9 (holdout) | 6 of 6 | byte-identical | identical as written (6,497 rows) | 66.4 -> **55.3 GB (-16.7 %)** | 1:08:26 -> 1:08:12 (-0.3 %) | 3,604 -> 3,642 % |
| D6h (holdout) | 8 of 8 | byte-identical | identical as written (3,195 rows) | 81.9 -> **60.3 GB (-26.4 %)** | 1:17:22 -> 1:20:01 (+3.4 %) | 3,744 -> 3,724 % |

- **Exact:** confirmed on all three sets.
- **Prediction "D6 peak 48 to 56 GB": narrowly wrong** (58.7 GB). The estimate took each held run
  as 10 GB from the rise of the per-run peaks; the new peak's stage is not profiled, so what sets
  the remaining 58.7 GB is not known yet.
- **Prediction "D6 wall within +3 %": held** (+2.4 %); D6h is +3.4 %, just outside it. Single arms on
  a shared cluster vary by a few percent (the two D6 ship arms: 1:15:09 and 1:16:18).
- **Prediction "the same cut on D9 and D6h": held** (-16.7 % and -26.4 %). D9 gains less: its ship
  peak was already lower (66 GB).

## Both exact memory cuts together: predictions (written 06:40 UTC, before the runs)

Branch `exp/dia-measured-lowmem` (fork), commit `05f79c726d46cd395958b4320ece0333ed918036`: the
pool spill (`06e7bf05`) with the study spill cherry-picked on top. The two touch separate code (the
search and PIN stage; the study finalize). Build 64173172 (slot `lowmem`, `WARM=spill`); arms
`lowmem-msx-q0`, `LOCALTMP=1` like the spill pair: D6 64173173, D1 64173174. Compared with
`shiplt-msx-q0`.

| prediction | basis |
|---|---|
| all PINs, `dia_quant` and protein group tables identical to `shiplt`'s | each cut is exact alone |
| D6 peak 56 to 62 GB (the study spill alone gave 58.7 GB) | the pool spill did not move D6's peak |
| D1 peak at most 221 GB (the pool spill alone gave 221.1 GB), at least 205 GB | the PIN stage's 211 GB stays |
| wall within +5 % of `shiplt` on both | +4.3 % (D1, pool spill) and +2.4 % (D6, study spill) alone |

### Both cuts together: D6 result (arm 64173173; compare jobs 64187171, 64187172)

Local checks on `05f79c72`: clippy clean; andes, output and search tests pass (`--no-fail-fast`,
2,391 tests, 0 failures).

| D6 | `shiplt-msx-q0` | `lowmem-msx-q0` |
|---|---|---|
| PINs | | 8 of 8 identical |
| `dia_quant` / protein group tables | | byte-identical / identical as written (3,212 rows) |
| peak RSS | 81.6 GB | **59.6 GB (-26.9 %)** |
| wall | 1:16:18 | 1:16:11 (-0.2 %) |
| CPU | 3,644 % | 3,695 % |

- **Predictions held:** identical outputs; peak 56 to 62 GB; wall within +5 %.

### Both cuts together: D1 result (arm 64173174; compare jobs 64243930, 64243933)

| D1 | `shiplt-msx-q0` | `lowmem-msx-q0` |
|---|---|---|
| PINs | | 6 of 6 identical |
| `dia_quant` / protein group tables | | byte-identical / identical as written (11,574 rows) |
| peak RSS | 336.6 GB | **222.3 GB (-33.9 %)** |
| wall | 5:12:05 | 5:25:08 (+4.2 %) |
| CPU | 4,381 % | 4,257 % |

- **Prediction "D1 peak at most 221 GB": narrowly wrong** (222.3 GB, 1.2 GB above the pool spill
  alone). The bound took the pool-spill arm's peak as fixed; a second arm of the same code varies by
  about that much. The PIN stage still sets the D1 peak.
- **Predictions held:** identical outputs; wall within +5 %.

## Memory verdict (measured slicing, ship commit `5d2cf6ca`)

| set | ship peak | both exact cuts | wall | what sets the new peak |
|---|---|---|---|---|
| D6 | 81.6 GB | 59.6 GB (-26.9 %) | -0.2 % | not profiled |
| D9 | 66.4 GB | 55.3 GB (-16.7 %, study spill alone) | -0.3 % | not profiled |
| D6h | 81.9 GB | 60.3 GB (-26.4 %, study spill alone) | +3.4 % | not profiled |
| D1 | 336.6 GB | 222.3 GB (-33.9 %) | +4.2 % | the PIN stage (prediction and pool scores on all pass-1 rows) |

Both cuts are exact (byte-identical PINs and study tables on every set checked), add no flag and no
constant, and cost at most about +4 % wall. Against main's 1 slice, the peak of measured slicing
falls from 4.6x to 3.3x on D6 (17.9 GB for main07-ms1) and from about 2.2x to 1.4x on D1 (155 GB for
1 slice, from the earlier profile; ratios computed against that figure, not a paired arm).
The next exact cut would be streaming the PIN stage, which sets D1's peak.
