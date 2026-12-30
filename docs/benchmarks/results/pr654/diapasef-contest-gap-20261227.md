# The D8a gap: the dim precursors are in the file and lose the nomination contest

Date 2026-12-27. Set D8a of the PR 654 benchmark, a single diaPASEF run
(`20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d`, 400 ng HeLa).
Arms `main-ms8` (depth 100) and `retr-ms8-k300` (depth 300), both at `--dia-mobility-slices 8`,
against DIA-NN 2.7.0 with the same search space.

## The question this answers

> **Corrections made to this page, newest first.** Sections that were refuted stay where they are,
> each with a warning beside it, because the measurement that refuted one is usually next to it.
>
> | what was withdrawn | what replaced it | where |
> |---|---|---|
> | "the deeper arm converts borrowed rows into direct ones" | the 2x2 says slicing does that, -23.5 points against depth's -0.2 at 4 slices | the README transfer section |
> | "the depth flag moves the rescorer onto cross-run evidence" | true of the weights, false of the rows: depth adds rows at the mix the run already had | same section |
> | "the matching far shares mean one problem, not a per-instrument quirk" | equal size, different population: `xfer` leads on SCIEX at 2.06, competition does not reach the top fourteen | the README SCIEX section |
> | "the gate features separate the rows beyond q = 0.1" | peak competition first, strong-ion coverage second, length third | the `rejfeat` section |
> | "the top separator is fragment evidence" | `p2_lone_gap` is a competition feature; I read the name and not the code | same section |
> | "the length gap is the ion count in disguise" | the trend survives in full at every fixed count | the `rejlen` section |
> | "pass 2 barely counts in the rescorer" | pass 2 holds 15 to 35 % of the weight; no single pass-2 feature matters much | the weights section |
> | the `shareaud` target-to-decoy column | nothing: a median over 7.9 M mostly-wrong target rows reads 0.00 for every feature | same section |
> | "slicing is a nomination fix and nothing else" | the rejected share falls too, 48.7 to 30.6 % | the `rejsplit` section |
> | "the depth flag is not a nomination fix on this set" | it is: never-scored 17.1 to 6.1 % at one slice | same section |
> | "the keep converts nomination into ranking losses" | artefact: the keep writes into the file that was measured | same section |
> | the 52.2 % nomination hole | overstated: it was built from the per-run PIN, which misses 18.2 % of accepted sequences | the table at the `dp_overlap` warning |

`diapasef-nomination-gap-20261226.md` left 34,684 DIA-NN precursors that andes scores and ranks
near q = 1, and `d8a_features.py` showed the best PSM of such a precursor matches one fragment
(`p1_dia_n_frag` median 1 against 14 for the shared ones). Three readings were open: the signal is
not in the file, the signal is in the file but not in the spectra andes builds, or the scan that
holds it is never scored.

## The answer, in one place

What carries the rest of the D8a gap is the **nomination contest inside the fragment-index vote**.
The chain of measurements in this file, in the order they were made:

| Reading | Test | Outcome |
|---|---|---|
| The signal is not in the file | DIA-NN's own quantities for the three groups | Refuted: the dropped precursors are dim (median quantity 36,680 against 107,100) but present, and their peak shape is the same |
| The spectra are too thin, one frame at a time | `--dia-frame-merge 2`, both sets | Refuted: -4.0 % on D8a, -11.6 % on D6, and a worse FDP |
| The candidate pool is too small | depth 600 under the merge, and depth 600 plain | Refuted: 421 of 3,035 recovered, and the plain depth series has flattened (+1.4 % from 300 to 600) |
| The evidence is not there at all | focused search over a 27,650-peptide database | Refuted: 55 % of the dropped precursors reach 1 % q with nothing competing |
| The row is in the table but cut per scan | join the focused PSM's scan back into the full PIN | 11 % of dropped precursors appear at that scan, against 66 % for the shared control |
| The good row is in the pre-cut PIN | `--dia-keep-per-peptide 1`, which keeps each peptidoform's best row | Refuted on D8a: +0.5 %, so the row is not there to keep |
| Predicted ion mobility can narrow the contest | `--dia-pred-mobility-margin` at 0.05, 0.1 and 1.0 | Refuted: -7.3 %, and the reason is measured, the CCS prediction's error is the width of a mobility slice |
| The RT term outweighs the fragment evidence in the two cuts | `--dia-rt-penalty-weight` at 0 and 0.25, D8a and D6 | Refuted: -24.4 % and -17.1 % at weight 0, so the cuts need the RT term; 0.25 costs 1.0 % and gains nothing |
| The focused search can say what beat the dropped row at its scan | compare RawScore for the same row at the same scan in both runs | It cannot: no row of 254 agrees, because three of the four null terms of the score are properties of the candidate pool |

So on D8a the vote never nominates the true precursor at the scan where it matches nine to eleven
fragments, and neither a deeper pool nor a cleaner spectrum nor a second ranking pass reaches it.
That claim rests on three things, not on the PIN alone: `rerank_pin` does the per-scan cut and the
peptide keep in one pass over the **pre-cut** PIN, which holds the whole 300-row retrieval pool for
each spectrum, so a keep rule that recovers nothing says the good row was never written; the MS1
gate is excluded by the gate arms of `diapasef-nomination-gap-20261226.md`, where widening it makes
D8a monotonically worse; and the depth series has flattened by 300.

Two attempts to narrow the contest with a global setting, the mobility gate and the RT weight, both
cost more than they gained, so what is left has to separate the dropped precursors from the rows
that beat them, row by row.

The same `--dia-keep-per-peptide 1` that does nothing here is worth 13.7 % on Orbitrap DIA and 7 to
9 % on sparse diaPASEF, which is the clearest statement of the difference: those sets lose rows at
the per-scan cut, D8a loses them at the vote.

## What DIA-NN's own intensities say

`d8a_intensity.py` splits DIA-NN's 101,598 precursors at 1 % q by what andes did with each one and
reads DIA-NN's quantities for the three groups. At depth 300:

| | never scored | scored, not kept | shared |
|---|---|---|---|
| precursors | 3,708 | 34,684 | 63,206 |
| median Precursor.Quantity | 36,650 | 36,680 | 107,100 |
| median Ms1.Area | 28,380 | 30,660 | 84,380 |
| median FWHM (min) | 0.0894 | 0.0891 | 0.1025 |
| median peak width (s) | 12.7 | 12.7 | 13.3 |

The share of each intensity decile that andes keeps rises monotonically with intensity:

| Decile (1 = dimmest) | kept, depth 100 | kept, depth 300 |
|---|---|---|
| 1 | 0.277 | 0.285 |
| 2 | 0.352 | 0.371 |
| 3 | 0.417 | 0.456 |
| 4 | 0.486 | 0.525 |
| 5 | 0.557 | 0.611 |
| 6 | 0.615 | 0.681 |
| 7 | 0.663 | 0.735 |
| 8 | 0.724 | 0.803 |
| 9 | 0.785 | 0.857 |
| 10 | 0.841 | 0.897 |

Two readings follow. The precursors andes drops are DIA-NN's dim ones, by a factor of 2.9 at the
median. And retrieval depth lifts the bright half (decile 10 from 0.841 to 0.897) while the dimmest
decile barely moves (0.277 to 0.285), which is what a deeper candidate list should do: it cannot
find signal that is not in the spectrum it searches.

Peak shape is not the difference. The three groups have the same FWHM and the same peak width to
within 5 %, so the dropped precursors are not broad, smeared or badly integrated. They are faint.

## Why one frame is the suspect

This section states the reading that motivated the frame-merge experiment below. The focused search
at the end of this page shows it is wrong, and it is kept here because the measurement that refuted
it only makes sense next to it.

andes builds one diaPASEF MS2 spectrum per frame, per isolation window and per mobility slice: see
`assemble` in `crates/input/src/timstof.rs`, which pools the selections of one `PasefPrecursor`,
and `read_dia_windows`, which gives every DIA window exactly one selection, one frame. A window is
revisited once per cycle, so one spectrum holds one point of the elution peak. DIA-NN instead reads
each fragment as a trace over the cycles of the peak.

With a median FWHM of 5.4 s on this high-speed method, the elution peak covers roughly five to six
cycles. A precursor whose fragments give a handful of ion counts per frame has those counts spread
over five frames and detected in none; summed over the frames of the peak the same ion is well
above the noise. That is the mechanism that fits all three observations: dim precursors, normal
peak shape, one matched fragment at the best-scoring scan.

andes does read neighbouring cycles, but only after the fact: the co-elution columns in
`crates/andes/src/bin/andes/dia.rs` trace the fragments that the centre scan already matched
(`row_features` starts from `scans[center]`). A precursor with one matched fragment in its centre
scan gets one trace, and `frag_corr` needs two. The trace stage cannot rescue what the single-frame
match did not find.

## The experiment this motivates

Branch `exp/dia-frame-merge` (commit `bb1b739e`) adds a hidden `--dia-frame-merge K` that pools
every K consecutive frames of one window and one mobility slice into one spectrum, which the
reader's `PasefPrecursor` already supports through multiple selections. The spectrum's retention
time becomes the mean of its frames.

K = 2 is the first arm. The co-elution span stays at `HALF_CYCLES` = 5, so it widens to ten frames,
about 9.5 s against a 13 s peak width; K = 3 would widen it past the peak, so it needs
`HALF_CYCLES` to scale with K before it is worth measuring.

Expected cost and risk, to be checked rather than assumed: half as many spectra (so the search
should be faster), twice the peaks per spectrum (so more candidates survive the index), coarser
retention time, and quantification reading half as many trace points.

## Result: merging two frames loses precursors

Jobs 62005586 (D8a) and 62005587 (D6), slot `fmerge`, binary `3946fd2b1b0d0381`, against the
`retr-ms8-k300` arms of the same depth. Both arms are eight mobility slices and depth 300, so the
merge is the only difference. The spectrum count halves exactly as intended: 712,320 against
1,424,520 on D8a.

| Set | Arm | Prec/run at matched FDP | Paired FDP at 1 % q | Wall (min) | Peak RSS (GB) |
|---|---|---|---|---|---|
| D8a | retr-ms8-k300 | 75,947 | 0.92 % | 67.7 | 177.7 |
| D8a | fmerge-ms8-m2-k300 | 72,912 (-4.0 %) | 0.99 % | 53.4 | 106.9 |
| D6 | retr-ms8-k300 | 20,628 | 1.01 % | 66.6 | 67.6 |
| D6 | fmerge-ms8-m2-k300 | 18,240 (-11.6 %) | 1.24 % | 56.7 | 53.8 |

The merge is cheaper (21 % less wall time and 40 % less memory on D8a) and worse on both sets, and
the measured FDP gets worse with it, which says the features lost discrimination rather than that
the cut moved. So the abundance reading above does not imply that pooling frames is the fix. At
least three mechanisms could explain the loss, and the first two are testable without new code:

1. Pool capacity. The re-rank pool is per spectrum, so halving the spectra halves the total number
   of candidate slots in the run. Arms `fmerge-ms8-m2-k600` and `fmerge-ms8-k600` separate this
   from the merge itself.
2. Interference. Summing two frames doubles the co-isolated peptides as well as the wanted one, so
   a crowded window gains nothing in ratio. This is the same effect that makes eight mobility
   slices beat one, running in the opposite direction.
3. Feature dilution. `HALF_CYCLES` stays at 5, so the co-elution window now spans ten frames
   against a 13 s peak, and the apex columns are measured over a window wider than the peak.

The cheap reading of the D6 FDP (1.01 % to 1.24 %) favours 2 or 3 over 1, because a pool shortage
would drop precursors without making the surviving scores less separable.

The capacity arms settle it. Jobs 62020855 and 62020856 run D8a at depth 600, with and without the
merge, so the merged arm has the same total number of pool slots as the unmerged depth-300 arm:

| Arm | Prec/run at matched FDP | Paired FDP at 1 % q | Wall (min) | Peak RSS (GB) |
|---|---|---|---|---|
| retr-ms8-k300 (merge 1, depth 300) | 75,947 | 0.92 % | 67.7 | 177.7 |
| fmerge-ms8-k600 (merge 1, depth 600) | 77,026 (+1.4 %) | 0.93 % | 98.0 | 295.0 |
| fmerge-ms8-m2-k300 (merge 2, depth 300) | 72,912 (-4.0 %) | 0.99 % | 53.4 | 106.9 |
| fmerge-ms8-m2-k600 (merge 2, depth 600) | 73,333 (-3.4 %) | 1.08 % | 77.8 | 166.7 |

Doubling the depth under the merge recovers 421 precursors of the 3,035 the merge lost, so pool
capacity is not the explanation. Interference, feature dilution or both are. The merge is parked:
the flag stays on `exp/dia-frame-merge` and is not worth another arm until something else explains
why a deeper spectrum scores worse.

The unmerged depth-600 arm is a useful by-product. It adds 1.4 % over depth 300 for 45 % more wall
time and 66 % more memory, so the depth series on D8a has flattened: 100 to 300 was +12.4 %, and
300 to 600 is noise.

## The focused search: the evidence is in the file, and the contest loses it

Job 62021628. Same run, same binary, same settings (eight slices, depth 300), but the database
holds only 27,650 peptides: 12,000 of the dropped group, 12,000 shared ones as a positive control
and all 3,650 never-scored ones that end in K or R. Nothing else competes for the per-spectrum
pool. `d8a_focus.py` writes it and `d8a_focus_read.py` reads the result.

| Group | peptides | any PSM | q <= 0.01 (PSM) | q <= 0.01 (precursor) |
|---|---|---|---|---|
| shared (control) | 12,000 | 0.999 | 0.982 | 0.886 |
| dropped | 12,000 | 0.985 | 0.553 | 0.256 |
| never scored | 3,650 | 0.940 | 0.499 | 0.387 |

In the full search every one of these dropped precursors sat at q near 1 and every never-scored one
had no PSM at all. With nothing competing, 55 % of the dropped group and 50 % of the never-scored
group reach 1 % q at PSM level. The fragments are in the spectra andes builds. What loses them is
the per-spectrum contest and the score, not extraction.

The q values in a 27,650-peptide database are optimistic, because the decoy space shrinks with the
target space and the 1 % cut therefore sits at a much lower score than in the full search. So the
right reading of the number is a floor on what evidence exists, not a forecast of what a full
search could reach. Even read that way it settles the question the intensity split left open: for
more than half of the dropped group the signal is there to be found.

That also explains why frame merging failed. It made each spectrum deeper in a run where depth was
not the limit at the extraction stage. The limit is which candidate wins the slot, and merging
halves the number of slots.

## Where in the contest they are lost: the per-scan cut

`d8a_scan_rank.py` takes the scan where each focused PSM matched and asks what the full run wrote
at that same scan. Both runs read the same file with the same slicing, so the scan numbers mean the
same thing. Job 62035115:

| Group | with a focused PSM | present at that scan in the full run | cut, fewer ions | cut, more ions |
|---|---|---|---|---|
| shared (control) | 11,990 | 7,860 (66 %) | 1,208 | 2,922 |
| dropped | 11,825 | 1,282 (11 %) | 4,961 | 5,582 |
| never scored | 3,432 | 27 (1 %) | 2,174 | 1,231 |

Medians at those scans for the dropped group: the focused PSM matches 9 to 11 ions, the weakest row
the full run kept at the same scan matches 9 to 10, and the best row matches 16. So the true
precursor is a real but middling interpretation of its own spectrum: something else in the same
25 Th window and mobility slice matches half again as many ions.

The decisive structural fact is the row count. The full run's PIN holds about ten rows per scan,
not the 300 the fragment index retrieved. `retained_top_n` in
`crates/andes/src/bin/andes/search/resolve.rs` keeps 300 PSMs per spectrum through the MS2
re-rank, and then `rerank_pin` in `crates/andes/src/bin/andes/dia.rs` cuts every spectrum down to
`--top-n` rows (ten in DIA) before the co-elution columns and the rescoring ever see them. A
precursor that is the eleventh-best interpretation of its spectrum is discarded before anything
that could recognise it runs.

That is a different bottleneck from retrieval depth, and it is cheap to test: arm
`retr-ms8-n10-k300` raises the written rows per spectrum to ten at the same retrieval depth.

**That framing is now refuted.** The arm below was a no-op, and the real test came later: arms
`retr-ms8-n25-k300` raise the cut to 25 on D6 and D8a and lose 3.7 % and 1.6 % of the precursors
(see "A bigger per-scan cut is not the same thing, and it is worse"). So the eleventh-best
interpretation of a spectrum is discarded, and letting it through costs identifications rather than
winning them. The cut is a structural fact about the PIN, and it is not a bottleneck that a bigger
cut relieves.

### A wasted arm, and what it did show

That arm was a no-op. `resolve_top_n` already sets `--top-n` to ten for `--dia`, so
`--top-n 10` asks for the default. I should have read the resolver before spending a run on it.

It did return something: byte-for-byte the same numbers as the baseline (75,947 precursors, 7,421
protein groups, 0.92 % paired FDP, 67.2 against 67.7 min), which is a clean determinism check of
the whole pipeline at a fixed decoy seed.

So the cut keeps ten rows per spectrum, not two. The dropped precursors are not eleventh; they are
not in the ten, and the shape of the problem stands: the rule picks per spectrum, so it keeps a
peptide where it has no competition and drops it where it matches best.

### A fourth instrument class: Orbitrap Astral

CI-astral is the set the keep rule had never been measured on, and it is the one that bounds the
claim. Job 62779047 (slot `kod`, binary `db14543d718834a7`), graded by job 62822403
(`r96/eval/pkastral.json`), at depth 300 and one mobility slice:

| Arm | Prec/run at matched FDP | FDP there | Wall (min) | Peak RSS (GB) | CPU eff |
|---|---|---|---|---|---|
| `retr-ms1-k300` | 205,815 | 0.92 % | 249.3 | 128.3 | |
| `pkeep-ms1-q1-k300` | **209,428 (+1.8 %)** | 0.92 % | 268.8 | 136.0 | 0.372 |
| DIA-NN 2.7.0 | 216,176 | 0.90 % | 39.1 | 43.0 | |

The gain is real and small: +1.8 % at the same measured FDP, for 8 % more wall time and 6 % more
memory. It closes the share of DIA-NN from 95.2 % to 96.9 %.

This refutes a reading that was easy to fall into. CI-exploris gains 13.7 % and is an Orbitrap set,
so "the keep rule is worth about 10 % on Orbitrap data" was the tempting summary. Two Orbitrap sets
now disagree by a factor of seven, so the instrument does not predict the gain.

It also refutes my first replacement for that summary. I wrote that what predicts the gain is
whether the search leaves precursors no row reaches, and the Astral yield run (job 62823735) says
no: 74.5 % of what the flag gains on CI-astral was absent from the baseline PIN, which is the same
share as D6's 75.8 %, while the gains are 1.8 % and 6.9 %. The unreachable share says the gain is
real evidence. It does not say how big the gain will be.

What tracks the size is headroom, how much the flag adds against what the search already accepted:

| Set | accepted at 1 % q | gained | gained as a share of the baseline | lost for each gained | net share | gain at matched FDP |
|---|---|---|---|---|---|---|
| CI-exploris | 301,168 | 52,953 | **17.6 %** | 0.19 | +14.2 % | +13.7 % |
| D6 | 88,489 | 7,655 | 8.7 % | 0.58 | +3.7 % | +6.9 % |
| CI-astral | 1,238,236 | 48,566 | 3.9 % | 0.56 | +1.7 % | +1.8 % |
| D1 | 220,861 | 7,790 | 3.5 % | 0.64 | +1.3 % | +1.4 % |
| D8a | 76,944 | 2,456 | 3.2 % | 0.80 | +0.6 % | +0.5 % |

CI-astral gains 48,566 precursors, almost as many as CI-exploris gains, and it is 1.8 % rather than
13.7 % because the baseline already accepts 1.24 million. CI-exploris is also the one set where the
flag loses few of its own rows to the moving boundary, 0.19 lost for each gained against 0.56 to
0.80 elsewhere. So the honest statement is that the flag adds a similar kind of evidence everywhere
and a similar amount of it, and the percentage depends on what the search had already found.

### A fifth set: CI-diapasef, the largest gap in the harness

CI-diapasef is six diaPASEF runs where andes reports a third of what DIA-NN does, the worst ratio in
the benchmark. Job 62779030 (slot `kod`), graded by job 62866585 (`r96/eval/pkdiapasef.json`):

| Arm | Prec/run at matched FDP | FDP there | Prec/run at 1 % q | FDP there | Wall (min) | Peak RSS (GB) |
|---|---|---|---|---|---|---|
| `retr-ms1-k300` | 33,802 | 0.78 % | 34,665 | 0.96 % | 398.3 | 112.9 |
| `pkeep-ms1-q1-k300` | **35,194 (+4.1 %)** | 0.88 % | 35,657 (+2.9 %) | 0.98 % | 441.3 | 117.7 |
| DIA-NN 2.7.0 | 93,652 | 0.80 % | 89,832 | 0.35 % | 162.1 | 46.3 |

The gain holds on a fifth set, and it is honest to say the two arms do not sit at the same FDP here:
the keep arm is at 0.88 % and the baseline at 0.78 %, both under the 1 % bound. At a nominal 1 % q,
where the two FDPs are within 0.02 points of each other, the gain reads 2.9 %, so take 2.9 to 4.1 %
as the range.

The row that matters most on this page is the last one. The keep rule moves andes from 36.1 % to
37.6 % of DIA-NN on this set. A 4 % gain against a gap of nearly three times is not progress on the
gap. CI-diapasef needs something other than the PIN cut, and this page does not have it.

### Where CI-diapasef's gap sits, and what the keep rule does to it

This set had never had the study D8a got. Job 62869531 takes the 94,885 precursors DIA-NN reports at
1 % q, pooled over the six runs, and splits them three ways against each andes arm: accepted, given a
row and then rejected, or never given a row at all (`scripts/dp_overlap2.sbatch`, report in
`r96/eval/dpoverlap2/`).

| Arm | DIA-NN precursors andes accepts | writes a row and rejects | never writes a row |
|---|---|---|---|
| `retr-ms1-k300` | 40,168 (42.3 %) | 13,447 (14.2 %) | **49,564 (52.2 %)** |
| `pkeep-ms1-q1-k300` | 40,905 (43.1 %) | 45,796 (48.3 %) | **8,882 (9.4 %)** |

> **This table is wrong and is kept for the record.** Its third column counts the precursors with no
> row in the *per-run* PIN, and `scripts/pinsource.sbatch` later showed that file is missing 18.2 %
> of what a run goes on to accept, because cross-run transfer writes into the merged PIN afterwards.
> The 52.2 % is therefore not the nomination hole, and the 9.4 % is not the keep rule closing it. The
> corrected split, from the rescored tables where no PIN choice can bias it, is further down this
> page: at one slice with depth 300 the never-scored share is **6.1 %**, and the keep leaves it
> exactly where it was. The paragraphs immediately below were written from the wrong numbers.

The keep rule nearly closes the nomination hole on this set: the precursors that never get a row
fall from 52.2 % to 9.4 %, so after the flag andes writes a row for 90.6 % of what DIA-NN reports.
And the accepted share barely moves, 42.3 % to 43.1 %. The losses did not go away. They moved from
retrieval to ranking, where 48.3 % of DIA-NN's precursors now sit in the PIN below the q cut.

That is the most useful thing this page has measured about CI-diapasef. More retrieval work on this
set is close to spent, since the candidates are already there. The remaining gap of nearly three
times is the rescorer failing to separate those rows from decoys, which is a different problem from
everything this page and the depth page have tried.

Two cautions on the numbers. The key is the bare sequence and the charge, pooled over runs, so it
ignores modifications and run identity: a peptide that DIA-NN finds in one run and andes finds in
another counts as agreement. So the accepted share is an upper bound and the never-written share is
a lower bound. The first version of this script kept andes's flanking residues (`K.PEPTIDE.R`) in
the key and matched 7 precursors out of 94,885, which is how the mistake was caught; an impossible
number is cheaper to notice than a plausible one.

#### The same split across the slice dose-response, and a prediction that holds

`scripts/dp_overlap3.sbatch` (job 63071806) repeats the split across 1, 4 and 8 slices with and
without each flag, on one key every arm can supply. The prediction was written into the script before
it ran: slicing should drain the third column steeply while the second column stays flat or grows,
because a precursor nominated for the first time still has to survive the rescorer.

| Arm | DIA-NN sequences andes accepts | writes a row but rejects | never writes a row |
|---|---|---|---|
| baseline, 1 slice | 28,501 (34.3 %) | 20,752 (25.0 %) | 36,717 (44.2 %) |
| 4 slices | 44,826 (53.9 %) | 22,135 (26.6 %) | 17,614 (21.2 %) |
| 8 slices | 53,663 (64.5 %) | 22,046 (26.5 %) | **8,052 (9.7 %)** |
| depth 300, 1 slice | 35,767 (43.0 %) | 17,236 (20.7 %) | 35,887 (43.2 %) |
| depth 300, 4 slices | 51,932 (62.5 %) | 18,149 (21.8 %) | 16,059 (19.3 %) |
| depth 300 plus keep, 1 slice | 36,390 (43.8 %) | 43,030 (51.7 %) | 3,731 (4.5 %) |
| depth 300 plus keep, 4 slices | 52,561 (63.2 %) | 29,739 (35.8 %) | **851 (1.0 %)** |

The prediction holds. Down the first three rows the nomination hole falls 44.2 to 21.2 to 9.7 %
while the ranking loss sits at 25.0, 26.6, 26.5 %, flat to within a point and a half. **Slicing is a
nomination fix and nothing else.**

The other two rules do something different from each other and from slicing, which the same table
makes visible for the first time:

- **The depth flag is not a nomination fix on this set.** At one slice it moves the never-written
  share by a single point, 44.2 to 43.2 %, and takes the ranking loss down by four, 25.0 to 20.7 %.
  Its 8.7 points of extra accepted sequences come almost entirely out of the rejected column. The
  deeper pool is not reaching sequences andes had no row for; it is changing which rows win.
- **The keep converts nomination losses into ranking losses wholesale.** At one slice it takes the
  never-written share from 43.2 % to 4.5 % and the ranking loss from 20.7 % to 51.7 %, while the
  accepted share moves 43.0 to 43.8 %. At four slices, 19.3 % to 1.0 % and 21.8 % to 35.8 %, with
  the accepted share moving 62.5 to 63.2 %. Almost every row the keep adds is then rejected, which
  is the honest reading of its +4.1 % on this set.

So after eight slices the binding constraint on CI-diapasef is the rescorer, not retrieval: 26.5 %
of DIA-NN's sequences already have an andes row that loses, against 9.7 % that have no row at all,
and with the keep the figures are 35.8 % against 1.0 %. Work that adds candidates is close to spent
on this set. Work that separates the rows already written from decoys is not.

**Two corrections to that paragraph, both from measurements taken after it was written.**

First, most of the rejected column is not within reach of any rescorer. `scripts/rejdepth.sbatch`
(job 63110801) reads the best q each rejected sequence actually reaches in `retr-ms4-k300`:

| best q reached | sequences | share of the rejected |
|---|---|---|
| 0.01 to 0.02 | 2,059 | 7.1 % |
| 0.02 to 0.05 | 2,766 | 9.6 % |
| 0.05 to 0.1 | 2,050 | 7.1 % |
| 0.1 to 0.25 | 2,966 | 10.2 % |
| 0.25 to 0.5 | 3,679 | 12.7 % |
| 0.5 to 1.01 | 15,417 | 53.3 % |

**76.2 % of the rejected sequences sit beyond q = 0.1** and over half beyond 0.5, while only 16.7 %
are within five times the cut. The prediction written in the script before it ran was "two thirds or
more beyond q = 0.1", and that holds. So the honest size of the rescoring headroom on this set is
about 4,825 sequences, **5.8 % of DIA-NN's 83,151**, not the 26.5 % the rejected column suggests. A
row that scores at q = 0.7 is almost certainly not the event DIA-NN reported, whatever its sequence
says.

Second, and more serious, **the never-written column of this table and of dp_overlap2 is measuring
the wrong file.** Both scripts build the written set from the per-run `*.pin` files and
skip `study.*.pin`, then take the accepted set from the rescored tables. Reading only the rescored
tables, `rejdepth` finds just **2,282** of DIA-NN's sequences that never reach any q in
`retr-ms4-k300`, where the row above says **16,059** have no row at all. The arms and the key are
identical, so the difference is the definition. A related sign of the same fault: the four-slice
depth row sums to 86,140 against the baseline row's 85,970, an excess of 170, which means a few
sequences are counted as both accepted and never-written.

`scripts/pinsource.sbatch` settles it on one CI-diapasef run of that arm:

| file | distinct target sequences | accepted sequences it is missing |
|---|---|---|
| per-run `<run>.pin` | 753,902 | **8,993 (18.2 %)** |
| merged `study.<run>.pin` | 2,841,700 | **0 (0.0 %)** |

The per-run PIN is missing nearly a fifth of what that run goes on to accept, and the merged PIN is
missing none of it, with 2,108,603 sequences the per-run file never had. Cross-run transfer runs
after the per-run search, so the merged file is the set of rows that are actually rescored and the
per-run file is not. **Every never-written figure in this document that came from dp_overlap2 or
dp_overlap3, including the 52.2 % that has been quoted as the nomination hole since 26 Dec, is
overstated**, and the sequences it counted as never nominated include ones andes found in another
run and transferred.

What survives is the direction, not the level: slicing still moves sequences into the accepted column
in every arm, and the fair-vote and keep results are unaffected because they were measured on
precursor counts at matched FDP, not on this split. `scripts/rejsplit.sbatch` (job 63113407) redoes
the three-way split for every arm from the rescored tables alone, where no choice of PIN file can
bias it and the three columns sum to the whole set by construction.

#### The split done right, and three of the conclusions above do not survive it

Job 63113407, every arm whose six rescored tables are complete, keyed the same way:

| Arm | accepts | scored and rejected | of those, within q 0.05 | never scored |
|---|---|---|---|---|
| baseline, 1 slice | 28,501 (34.3 %) | 40,464 (48.7 %) | 4,119 (5.0 %) | 14,186 (17.1 %) |
| 4 slices | 44,826 (53.9 %) | 30,940 (37.2 %) | 4,486 (5.4 %) | 7,385 (8.9 %) |
| 8 slices | 53,663 (64.5 %) | 25,442 (30.6 %) | 4,305 (5.2 %) | 4,046 (4.9 %) |
| depth 300, 1 slice | 35,767 (43.0 %) | 42,349 (50.9 %) | 4,866 (5.9 %) | 5,035 (6.1 %) |
| depth 300, 4 slices | 51,932 (62.5 %) | 28,937 (34.8 %) | 4,825 (5.8 %) | 2,282 (2.7 %) |
| depth 300 plus keep, 1 slice | 36,390 (43.8 %) | 41,726 (50.2 %) | 5,072 (6.1 %) | 5,035 (6.1 %) |
| depth 300 plus keep, 4 slices | 52,561 (63.2 %) | 28,308 (34.0 %) | 4,957 (6.0 %) | 2,282 (2.7 %) |

The prediction in the script was half right. The never-scored column is far smaller than the
never-written column it replaces, 17.1 against 44.2 at one slice, but it is not single digits there
as predicted, and it does still fall steeply with slice count, which was the stated alternative.

Three statements made above from the broken instrument are now withdrawn:

- **"Slicing is a nomination fix and nothing else" is wrong.** The rejected column falls with slice
  count too, 48.7 to 37.2 to 30.6 %, where the broken split showed it flat at about 26 %. Slicing
  improves both columns, which makes sense: a thinner slice both reaches candidates it had missed
  and gives every candidate a cleaner spectrum to be scored against.
- **"The depth flag is not a nomination fix on this set" is backwards.** At one slice it takes the
  never-scored share from 17.1 % to 6.1 %, nearly two thirds of it, while the rejected share moves
  the wrong way, 48.7 to 50.9 %. The depth flag reaches candidates that had no scored row at all.
  The earlier reading said the opposite, and it said so because the per-run PIN it measured does not
  contain the rows the depth flag adds.
- **"The keep converts nomination losses into ranking losses wholesale" is an artefact of the file.**
  In this split the keep barely moves anything: never-scored is identical to the no-keep arm at both
  slice counts, 6.1 % and 2.7 %, and the accepted share moves under a point. The dramatic 43 % to
  4.5 % swing came from measuring the per-run PIN, which is exactly the file the keep rule writes
  more rows into, so the instrument was measuring the flag's input rather than its effect.

What the corrected table says instead, and it is a cleaner result than any of the three it replaces:
**the recoverable ranking headroom is a near-constant 5 to 6 % of DIA-NN's sequences in every arm.**
Not one flag, and not slicing from one to eight, moves the sequences that sit within five times the
q cut by more than a point. Everything each lever buys comes from the other two columns. So after
eight slices the shape of the remaining gap on CI-diapasef is 64.5 % accepted, 4.9 % with no scored
row, about 5 % close enough to the cut that better ranking could take them, and about 25 % that have
a row scoring beyond q = 0.1, where the row andes wrote is most likely not the event DIA-NN reported.
That last quarter is the real target, and neither a deeper pool nor a finer slice nor a fairer vote
touches it.

#### What that quarter looks like, and the prediction it refutes

`scripts/rejfeat.sbatch` (job 63121896) compares the merged-PIN features of the rows andes accepts
against the rows it leaves beyond q = 0.1, DIA-NN sequences only, from one run of `retr-ms4-k300`:
155,200 accepted rows against 55,561 far rows. Ranked by the difference of medians in pooled
standard deviations:

| feature | accepted median | far median | difference in pooled sd |
|---|---|---|---|
| `p2_lone_gap` | 0 | -0.577 | **0.92** |
| `p2_any6` | 1 | 0.833 | **0.79** |
| `pep_len` | **16** | **13** | **0.71** |
| `p2_ms1_ppm` | 2.53 | 3.53 | 0.61 |
| `p2_rterr` | 0.193 | 0.366 | 0.60 |
| `p2_shared` | 0 | 0.125 | 0.52 |
| `p2_ms1_off` | 8 | 12 | 0.48 |
| `p2_angle` | 0.642 | 0.531 | 0.46 |
| `p2_gap` | -2.92 | -5.04 | 0.44 |
| `xr_max` | 1.86 | 0.099 | 0.32 |

The prediction written in the script was that the **gate** features would separate most, because a
row at the wrong elution point can still match ions by chance, and that the ion counts would separate
less. **That is wrong.** The MS1 mass error and the retention-time error come fourth and fifth. These
rows are mostly in the right place.

**Correction to my first reading of this table, made the same hour.** I first wrote that the two top
separators are fragment-evidence features, and that the quarter is short peptides with thin evidence.
That was wrong about the top feature, because I read the name and not the code. `p2_lone_gap` is set
in `pass2.rs` as `-lost`, where `lost` sums the per-ion terms of every peak that **another row claims
more strongly**. It is a competition feature, not an evidence feature. Read correctly, the ranking
says something else:

- **The strongest separator is peak competition.** The accepted median is 0, so the typical accepted
  row loses nothing to a competitor at all; the far median is -0.577, so the typical far row does.
  `p2_shared`, the share of this row's claimed peaks that another row owns, says the same thing from
  the other side, 0 against 0.125, and ranks sixth. Two of the top six features are the same effect.
  Size that 0.92 carefully, though: the feature is zero whenever a row loses nothing, so a median
  that reads 0 against -0.577 is really the incidence crossing the halfway mark. Counted directly,
  **39.0 % of accepted rows lose something against 54.8 % of far rows**, a 16-point difference rather
  than a chasm, and the loss is -0.61 in both groups when it happens.
- **Second is coverage of the strong ions.** `p2_any6` is the share of the six most intense library
  ions that are present: 1 accepted, 0.833 far, so the typical far row is missing one of six.
- **Third is length**, 16 residues against 13.

That points somewhere different and more useful. The quarter is not mostly rows looking in the wrong
place, and not mostly rows with no evidence. It is substantially rows whose peaks andes has awarded
to a different precursor. DIA-NN reports the sequence; andes finds the same peaks and gives them to
somebody else, so the row it writes for that sequence is stripped of its evidence and scores far from
the cut. That is an assignment problem between competing precursors, which is a different class of
work from any of the three levers measured here, and it is also the class that the OpenSWATH and
mProphet lineage handles with explicit interference scoring.

The rule behind the feature is strict winner-take-all. `pass2.rs` maps each (spectrum, peak) pair to
the single row with the highest `p2_llr` that claims it, and every other claimant adds that peak's
term to its own `lost`. Two precursors that genuinely co-elute in one 25 m/z window and share a
fragment m/z are not an unusual case in DIA, and under this rule the weaker one pays the full term.

**Read before the next result lands,** because the obvious conclusion does not follow. `p2_lone`,
`p2_lone_gap` and `p2_shared` are written into the feature vector only; grep finds no filter or gate
that reads them. The rescorer therefore sets their weight from how well they separate targets from
decoys, which bounds what this table can mean. If the decoy contrast is near zero the weight is near
zero, and then these features cannot be sending the far rows far: they are a **symptom** of a row
that lost its peaks to a better explanation, not the cause of its rejection. If the decoy contrast is
large the weight is earned, and the penalty is doing the job it exists for. The one way the feature
is itself at fault is narrow: a large decoy contrast for the wrong reason, because decoys do not
co-elute with real precursors the way a true neighbour does. Job 63124547 measures the contrast; it
cannot by itself pick between those three, and saying so now is cheaper than saying so afterwards.

**The contrast came back broken, and the fault is mine again.** `scripts/shareaud.sbatch` (job
63124547) read the median of all 7.9 M target rows against the median of all 7.9 M decoy rows and
reported **0.00 for every one of the six features, `p2_llr` included**. `p2_llr` is the main
discriminant; it cannot carry no information. The statistic is what failed. One run's PIN holds about
7.9 M target rows behind roughly 50 k accepted sequences, so the great majority of target rows are
wrong assignments and both medians sit in the same junk regime. A median cannot see a difference that
lives in the tail. That column should be read as nothing at all, not as evidence.

One part of that job does survive, because it does not depend on the median. The share of rows that
lose any evidence to a competitor is **51.5 % of targets against 51.7 % of decoys**, nearly the same
number, while within the targets it is 39.0 % of accepted rows against 54.8 % of far rows. Peak
sharing is therefore about as common in decoys as in targets, which is the first hint that the
penalty carries little information about which rows are right. The median loss when a row does lose
is -0.61 in all four groups, so the magnitude is near constant and it is the incidence that varies.

`scripts/shareauc.sbatch` replaces the median with the area under the ROC curve on a bounded random
sample of each group, which uses the whole distribution, plus the 90th and 99th percentiles where the
accepted rows actually live. Its prediction is in its header: `p2_llr` and `p2_gap` clearly above
0.5, `p2_lone_gap` near 0.5 on the strength of that 51.5-against-51.7 reading.

That is the third fault in my own instruments today, after the sign error in `windensity` and the
written-set definition in the `dp_overlap` scripts. The pattern in all three is the same: a statistic
chosen before checking what the data it reads actually looks like.

#### The answer was written on disk, and it says symptom

`shareauc` came back with **every feature at 0.499 to 0.504**, `p2_llr` included. That is not a
broken statistic this time, it is arithmetic. About 50 k sequences are accepted out of 7.9 M target
rows, so the positives are 0.6 % of the class. A feature that separated that 0.6 % perfectly and told
nothing about the rest would score 0.5 x 0.994 + 1.0 x 0.006, which is 0.503. The measurement is
exactly as sensitive as the dilution allows, which is to say not at all, and no marginal row-level
statistic over a whole PIN can answer the question.

The question needed the rescorer's own weights, and the rescorer writes them to
`*.percolator.weights.txt` beside every run. Mean absolute normalised weight over the three
cross-validation bins, from `study.*Alpha_01`, with the three runs checked for agreement:

| rank | feature | mean abs weight | mean weight |
|---|---|---|---|
| 2 | `dia_jf_llr_max` | 0.861 | +0.861 |
| 3 | `dia_jf_llr` | 0.735 | -0.735 |
| 4 | `p1_andesms2_cos_norm` | 0.297 | -0.297 |
| 5 | `p1_peplen` | 0.235 | -0.235 |
| 25 | `p2_lone` | 0.076 | -0.076 |
| 31 | `p2_any6` | 0.065 | -0.065 |
| **33** | **`p2_lone_gap`** | **0.062** | +0.062 |
| **36** | **`p2_shared`** | **0.049** | +0.049 |
| 71 | `p2_gap` | 0.021 | -0.021 |

(`m0` tops the list at 0.990 and is the intercept, not a feature.)

**The pre-registered symptom branch is the one that holds.** The two competition features rank 33rd
and 36th at about 7 % of the leading feature's weight. Alpha_02 puts them 46th and 82nd at 0.036 and
0.016, Alpha_03 puts them 36th and 47th at 0.054 and 0.035, so across three runs they carry 2 to 9 %
of the top weight. The rescorer is not rejecting the far rows because their peaks went to a
competitor. Peak sharing is what happens to a row that has already lost, and `shareaud`'s incidence
figures agree: 51.5 % of targets share against 51.7 % of decoys, which is no information at all.

Two things in that table matter more than the feature I went looking for.

**Pass 2 counts less per feature, not less in total, and I overstated this at first.** `p2_llr` ranks
15th, 21st and 32nd in the three runs and `p2_gap` 71st, while `dia_jf_llr_max` and `dia_jf_llr` hold
the top two places in every run. From that I first wrote that pass 2 reaches the rescorer at about a
tenth of the weight of the cross-run evidence. Summing absolute weight by feature block says
otherwise, because the two cross-run features concentrate their weight while pass 2 spreads over about
thirty features. On `retr-ms4-k300`, CI-diapasef, the blocks read **p1 50.7 %, p2 17.9 %, cross-run
`dia_jf` 26.9 %, `xr` 1.5 %**. Pass 2 holds between 15 % and 35 % of the weight on every set measured.
The right statement is that no single pass-2 feature matters much, not that pass 2 does not matter.

The same block sums show something I did not go looking for, across 30 arm-and-set pairs that already
had weights files on disk:

| set | arm | p1 | p2 | `dia_jf` |
|---|---|---|---|---|
| CI-diapasef | `andes` (no depth) | 55.9 % | 32.2 % | **3.7 %** |
| CI-diapasef | `retr-ms1-k300` | 45.5 % | 27.8 % | **19.3 %** |
| CI-diapasef | `retr-ms4-k300` | 50.7 % | 17.9 % | **26.9 %** |
| CI-exploris | `andes` (no depth) | 53.9 % | 35.3 % | **2.3 %** |
| CI-exploris | `retr-ms1-k300` | 54.5 % | 21.4 % | **17.7 %** |
| D1 | `andes` (no depth) | 58.1 % | 30.5 % | **3.9 %** |
| D1 | `retr-ms1-k300` | 54.1 % | 25.3 % | **12.5 %** |

**The retrieval-depth flag moves the rescorer onto cross-run evidence.** Without it the cross-run
block holds 2 to 4 % of the weight on every set; with it, 12 to 27 %. That is a measured mechanism for
the depth gain rather than a guessed one, and it fits the earlier finding that the depth pays on
diaPASEF and not on a single Orbitrap set: a deeper pool gives cross-run transfer more candidates to
agree about. On the single-run D8a set the cross-run `xr` block is exactly 0.0 % and pass 1 takes 67
to 77 %, which is what a set with no other run to borrow from should look like.

Three cautions on that table. Each row is the first run of its arm, not an average over runs. Three
arms parsed to zero in every block, which marks a weights file that the full fileset truncated rather
than a result. And a weight share is not a contribution to any single identification, only a statement
about what the fitted model leans on.

**Length is weighted against, not for.** `p1_peplen` is 4th, 5th and 9th across the runs with a weight
of -0.16 to -0.26, so the rescorer *lowers* the score of long peptides. Yet `rejlen` shows long
peptides accepted far more often at a fixed ion count. Both are true together only if length's whole
advantage comes through the evidence features it correlates with, and the rescorer subtracts back the
part that length alone predicts. That is the opposite of a length bias in the rescorer, and it means
the fair vote's gain cannot be repeated at this stage by reweighting length.

The method lesson is plainer than any of it. Two jobs, `shareaud` and `shareauc`, went to infer
feature weights from feature distributions, and the fitted weights were already written to disk
beside every run. I should have looked for the model's own output before measuring a proxy for it.

`xr_max` supports the same picture from another side: the far rows carry almost no cross-run support,
0.099 against 1.86, so whatever happens to them happens in every run rather than once.

That reading can be made exact, because of how the far set is built. `rejfeat` and `rejlen` both take
the **best q a sequence reaches in any of the six runs**, so a sequence counted as far has no accepted
row anywhere in the set, not merely in the run whose PIN supplied the features. Cross-run transfer
therefore had no donor to transfer from, which is why `xr_max` sits near zero on exactly these rows.
It also bounds what transfer can do for them: the remaining quarter is not a transfer that failed to
fire, it is a precursor that no run in the set ever found convincingly. Better transfer cannot reach
it, and nor can a deeper pool once the depth series has flattened, which it has by 300 to 600.

Two cautions on this table: the medians are over every row of those sequences rather than each
sequence's best row, and one run of six is read, so the ordering is what this supports and not the
exact gaps.

#### The length effect is not the ion count, and that is my second wrong mechanism here

Length and matched ion count are mechanically linked, because a short peptide has fewer fragments to
match at all, so the 16-against-13 gap could have been the ion count under another name.
`scripts/rejlen.sbatch` (job 63124147) holds the count fixed. The prediction in its header was that
the length trend would largely collapse, because `p2_gap` and `p2_lone_gap` are sums of per-ion terms
and should grow with the count. **It does not collapse at all.** Share of rows accepted, by length
down each column and by matched ions across the rows:

| matched ions | <=9 | 10-12 | 13-15 | 16-19 | 20+ |
|---|---|---|---|---|---|
| <=3 | 27.6 % | 55.9 % | 70.8 % | 81.0 % | 84.6 % |
| 4-5 | 32.2 % | 47.6 % | 65.3 % | 79.5 % | 77.8 % |
| 6-7 | 37.9 % | 47.4 % | 62.7 % | 79.4 % | 77.2 % |
| 8-9 | 54.1 % | 54.9 % | 66.8 % | 81.5 % | 79.7 % |
| 10+ | 83.4 % | 85.5 % | 91.0 % | 95.0 % | 93.4 % |

Ignoring the count entirely, the share runs 52.1 % at nine residues or fewer to 83.5 % at sixteen to
nineteen. **Inside the 6-to-7-ion row alone it runs 37.9 % to 79.4 %**, a spread as wide as the
marginal one. The count explains close to none of the length effect, and the two act as separate
axes: the count is worth about 40 points on its own at the short end, and length about 40 points at a
fixed count.

The mechanism I proposed is refuted directly rather than by inference. Median `p2_gap` across the
five lengths inside the 6-to-7-ion row reads -6.42, -6.25, -6.25, -6.11, -6.69, which is flat;
`p2_cos_sum` reads 0.835 to 0.855, also flat. The score features do not grow with length at a fixed
count, so they cannot be carrying the length effect. That is two wrong mechanisms in a row from me on
this one question, both written down before the measurement and both killed by it.

What is left is specificity, which the ion count does not measure. Six matched ions on a nine-residue
peptide is a larger share of what that peptide can produce and a weaker claim at the same time, since
more competing sequences can produce a similar pattern in the same window. This also warns against
the fix I was about to propose. Normalising the score by the fragments a peptide could produce would
raise short peptides, and nothing here says their matches deserve it. The one piece of evidence that
does point that way is the fair vote, which gives short peptides a fairer chance at the vote cut and
raises identifications **at a lower entrapment FDP**, so at least at that stage the bias was real
rather than protective. Whether the same holds at the rescoring stage needs an arm, not an argument.

Three cautions. The second column is an upper bound on what better ranking could recover: a sequence
counts as written if any PIN row carries it, including a row from the wrong scan while the true
precursor was never nominated. The key here is the bare sequence without charge, because the older
arms' rescored tables have no charge column, so these rows are not comparable with the two above
them, only with each other. And the two eight-slice flag arms were still searching when this ran, so
their rows are missing rather than zero; the script reports them as incomplete rather than filling
them in from the runs that had finished.

### The 38 % is an unsliced arm, and MBR does not explain the rest

Two cautions belong beside the "a third of DIA-NN" figure, because both change what it means.

First, the arms on this page are `ms1`, one mobility slice. The mobility sweep in the README
measured the same set at eight slices and got 64,677 precursors for each run at a nominal 1 % q
(FDP 0.93 %), against 27,909 at one slice. At a matched paired FDP that arm is 69 % of DIA-NN, not
37.6 %. So most of the distance this page reports is a harness choice and not a limit of the search.
The depth and the keep flag have never been measured on top of eight slices on this set: eight
slices already needs 247 GB at depth 100, and depth 300 raises the pool, so the arm would risk the
400 GB bound that already stops sixteen slices.

At equal slicing the order of the two hardest sets reverses. At eight slices CI-diapasef is 69 % of
DIA-NN and D8a is 61 %, so D8a is the harder of the two, and CI-diapasef only reads worse here
because its arms are unsliced.

Second, a plausible explanation was wrong. andes searches each run alone, with no match between
runs, while the DIA-NN count comes from its final report, which is the second pass. Job 62884228
reads both reports:

| Set | DIA-NN first pass, prec/run median | DIA-NN final, prec/run median | What the second pass adds |
|---|---|---|---|
| CI-diapasef | 85,939 | 89,716 | +4.4 % |
| D1 | 86,560 | 85,141 | -1.6 % |
| CI-exploris | 56,388 | 54,252 | -3.8 % |

So DIA-NN's first pass already holds nearly the whole count on this set. Match between runs is not
where the gap comes from, and the guess that it was is refuted. D6's medians move by more, but its
four runs are four different loads from 0.75 to 15 ng, so a median over them is not one quantity.

## The lever that follows: keep each peptidoform's best row

Branch `exp/dia-peptide-keep` (commit `f946d28e`) added a hidden `--dia-keep-per-peptide K`, since
collapsed to a switch. After the per-scan cut it ranks the same rows a second time by peptidoform
(the peptide column with the charge one-hot columns) and keeps each one's best row wherever it is.
The extra rows are bounded by the search space rather than by the number of spectra, which means one
row for each peptidoform, charge and run.

That bound is much larger than this page first said. It read "at most one row per nominated
peptidoform", which omitted the charge and the run, and it never gave a number. Job 62779706
measured the stored PINs row by row:

| Quantity | D6 (4 runs) | CI-exploris (6 runs) | CI-astral (6 runs) | D8a (1 run) |
|---|---|---|---|---|
| rows without the flag | 2,010,688 | 2,956,356 | 17,075,991 | 11,099,962 |
| rows with the flag | 19,582,242 | 27,051,781 | 82,278,761 | 19,876,278 |
| rows the flag adds | 17,571,554 | 24,095,425 | 65,202,770 | 8,776,316 |
| rows the flag removes | 0 | 0 | 0 | 0 |
| shared rows whose score moved | 0 | 0 | 0 | 0 |
| added rows for each peptidoform, median | 2 | 4 | 6 | 1 |
| added rows for each peptidoform, largest | 12 | 18 | 18 | 3 |

The PIN gets 9.7 times longer on D6, 9.1 times on CI-exploris, 4.8 times on CI-astral and 1.8 times
on D8a, whose baseline PIN is already long. The largest count for one peptidoform is three times the
run count on the first three sets, which is one row for each charge from 2 to 4, so the bound
behaves as the design says. On disk the CI-astral arm is 375 GB against the baseline's 237 GB.
The flag is purely additive: it removes no row, and not one row that both arms hold changes its
score. The wall time and the memory in the tables below are measured with that longer PIN, so the
rescoring absorbs the length; the cost is disk.

(`scripts/keep_rows.sbatch`, report in `r96/eval/keeprows/`.)

### The gain is new precursors, not a moved boundary

A longer list moves the FDR boundary, so a count can rise for the wrong reason. Job 62782219 takes
the precursors each arm accepts at a nominal 1 % q from the rescored target tables, and asks how
many of the keep arm's new precursors had no target row at all in the baseline PIN
(`scripts/keep_yield.sbatch`, reports in `r96/eval/keepyield/` and `keepyield2/`, jobs 62782219 and
62782955).

| Quantity | CI-exploris | D6 | D1 | D8a |
|---|---|---|---|---|
| accepted without the flag | 301,168 | 88,489 | 220,861 | 76,944 |
| accepted with the flag | 343,951 | 91,724 | 223,645 | 77,427 |
| gained with the flag | 52,953 | 7,655 | 7,790 | 2,456 |
| lost with the flag | 10,170 | 4,420 | 5,006 | 1,973 |
| **gained precursors absent from the baseline PIN** | **49,054 (92.6 %)** | **5,806 (75.8 %)** | **4,499 (57.8 %)** | **1,043 (42.5 %)** |
| gain at a matched FDP, for reference | +13.7 % | +6.9 % | +1.4 % | +0.5 % |

Put the two measurements together and the flag has a hit rate. It writes many rows to find a few
precursors, and the hit rate is what differs between the sets:

| Set | rows added | new accepted precursors | new precursors for each million rows added |
|---|---|---|---|
| CI-exploris | 24,095,425 | 49,054 | **2,036** |
| CI-astral | 65,202,770 | 36,197 | **555** |
| D6 | 17,571,554 | 5,806 | **330** |
| D8a | 8,776,316 | 1,043 | **119** |

The disk cost is close to constant and the return is not: CI-exploris returns 17 times more for
each row written than D8a does. This does not predict the percentage gain either, since CI-astral
returns more for each row than D6 and gains less, for the reason the Astral section gives.

The last two rows of the table above fall together. Where the flag reaches precursors the baseline never wrote a row
for, it gains; where the gained precursors were already in the PIN and only failed the q cut, it
gains little. On D8a 57 % of the gained precursors were already there, and the arm gains 0.5 %. That
is the same statement as the rest of this page: D8a loses in ranking, and the per-scan cut is not
its problem. The losses are the boundary moving under the longer list, which is the same effect
behind the per-run protein-group drop below. These counts are at a nominal 1 % q and pooled over
the runs, so they are not the FDP-matched numbers in the tables; they locate the gain, they do not
size it.

It is a peptide-centric safety net over a spectrum-centric search, which is what a trace-based tool
does by construction. Arms `pkeep-ms8-q1-k300` on D8a and D6 measure it.

### A bigger per-scan cut is not the same thing, and it is worse

The row-level work above says the per-scan cut and not the retrieval pool decides how many rows a
spectrum keeps. The obvious reading is that the cut is the binding constraint, so raising it should
help. Arms `retr-ms8-n25-k300` on D6 and D8a (jobs 62779532 and 62779533) set `--top-n 25` against
the default 10 at the same retrieval depth 300, and graded by jobs 62789724 and 62791712 they say
the opposite.

| Arm | What it changes | D6 prec/run | D6 FDP | D8a prec/run | D8a FDP |
|---|---|---|---|---|---|
| `retr-ms8-k300` | cut 10, depth 300 | 20,720 | 0.83 % | 76,332 | 0.92 % |
| `retr-ms8-n25-k300` | **cut 25**, depth 300 | **19,951 (-3.7 %)** | 0.79 % | **75,142 (-1.6 %)** | 0.93 % |
| `pkeep-ms8-q1-k300` | cut 10 plus the keep rule | **22,155 (+6.9 %)** | 0.91 % | **76,746 (+0.5 %)** | 0.91 % |
| DIA-NN 2.7.0 | | 23,991 | 0.77 % | 112,694 | 0.87 % |

The bigger cut loses on both diaPASEF sets, by 3.7 % on the sparse one and 1.6 % on the dense one,
and it costs 3 more minutes on D8a for that. Two sets agree on the direction.

(The andes rows here are recomputed from `r96/eval/n25d6.json` and `n25d8a.json` with one rule for
all of them, so they sit within 0.5 % of the numbers elsewhere on this page, which come from the
grader's own sweep. The comparison between the rows is the point.)

The reasoning error is worth naming. "The cut binds the PIN" is true, and it does not follow that a
bigger cut helps. Raising the cut fills the extra places by the same spectrum-centric ranking that
already chose the first ten, so it adds the 11th to 25th best candidate of each spectrum: more of
what the rescorer already rejected. The keep rule fills places by a different criterion, the best
row of each peptidoform, and that is why it gains where the bigger cut loses. The lesson is that
the criterion matters and the number of places does not.

This also answers a question the pull request has to answer: the keep rule is not a cheaper form of
a bigger per-scan cut. The bigger cut was measured and it is worse.

### Result: it pays on D6 and does nothing on D8a

Jobs 62082803 and 62082804, slot `pkeep`, binary `dba854c95a10347d`, against `retr-ms8-k300` at the
same depth and slices.

| Set | Arm | Prec/run at matched FDP | Paired FDP at 1 % q | PG/run | PG FDP | Wall (min) | Peak RSS (GB) |
|---|---|---|---|---|---|---|---|
| D6 | retr-ms8-k300 | 20,628 | 1.01 % | 3,270 | 1.34 % | 66.6 | 67.6 |
| D6 | pkeep-ms8-q1-k300 | **22,051 (+6.9 %)** | 0.95 % | 2,935 | 0.95 % | 72.3 | 72.9 |
| D8a | retr-ms8-k300 | 75,947 | 0.92 % | 7,421 | 1.60 % | 67.7 | 177.7 |
| D8a | pkeep-ms8-q1-k300 | 76,356 (+0.5 %) | 0.91 % | 7,420 | 1.50 % | 75.8 | 178.0 |

On D6 the rule adds 6.9 % precursors at a better measured FDP for 9 % more wall time and 8 % more
memory, and it also tightens the protein-group FDP from 1.34 % to 0.95 % while reporting 10 % fewer
groups. On D8a it is noise.

The cut log says the rule fires hard in both: on D8a it keeps 19,876,278 of 295,811,340 PIN rows,
8,776,316 of them only because they are a peptidoform's best row.

### What the D8a null result rules out

The scan-rank diagnostic could not tell "cut after nomination" from "never nominated at that scan",
because the PIN it reads is written after the cut. This arm answers it. If the good row were in the
pre-cut PIN, keeping every peptidoform's best row would have recovered it. It did not, so on D8a
the good row is mostly not in the pre-cut PIN at all: the fragment-index vote never nominated the
true precursor at the scan where it matches nine to eleven fragments.

That fits the depth series on the same set: 100 to 300 was +12.4 %, 300 to 600 only +1.4 %. A
25 Th diaPASEF window at 400 ng holds on the order of a hundred thousand candidates per charge, and
ranking them by matched-ion count cannot float a ten-ion true match into the top 300 when thousands
of wrong peptides match more. Depth alone will not reach it; the candidate set has to be narrowed
by evidence the vote does not use yet, which on diaPASEF means the predicted ion mobility of the
slice and the predicted retention time.

D6 is the opposite case and that is why the same flag pays there: 0.75 to 15 ng, sparse windows, so
the true precursor is nominated and the per-scan cut was what dropped it.

### Validation in flight

A 6.9 % gain on one set at one seed is not a result yet. Jobs 62140845 (`pkeep-ms8-q1-k300-s7`, the
D6 seed-7 replicate against the existing `retr-ms8-k300-s7`) and 62140847 (`pkeep-ms1-q1-k300` on
CI-exploris, the Orbitrap cost check against `retr-ms1-k300`) are running.

### The seed replicate agrees, and names a cost

| Set | Seed | Arm | Prec/run at matched FDP | FDP at 1 % q | PG/run | PG FDP | Wall |
|---|---|---|---|---|---|---|---|
| D6 | default | retr-ms8-k300 | 20,628 | 1.01 % | 3,270 | 1.34 % | 66.6 |
| D6 | default | pkeep-ms8-q1-k300 | 22,051 (+6.9 %) | 0.95 % | 2,935 | 0.95 % | 72.3 |
| D6 | 7 | retr-ms8-k300-s7 | 20,103 | 1.02 % | 3,173 | 0.69 % | 66.1 |
| D6 | 7 | pkeep-ms8-q1-k300-s7 | 21,844 (+8.7 %) | 0.97 % | 2,889 | 0.90 % | 73.2 |

Two decoy seeds agree on sign and size: the peptide-centric keep is worth 7 to 9 % more precursors
on sparse diaPASEF for about 10 % more wall time. That is a real gain, not a seed artefact.

The replicate also exposes a cost the first arm hid. Protein groups per run fall by about 10 % in
both seeds (2,935 against 3,270, and 2,889 against 3,173), and the protein-group FDP moves in
different directions in the two seeds, so the protein layer is not simply better.

### The D6 protein-group drop is the one-peptide tail, not lost evidence

`eval/pkeep_pg_shift.py` (job 62413033) compares the two arms' per-run `protein_groups.tsv` at
`protein_q <= 0.01` by lead accession, over the union of the runs.

| Set | Arm | Groups in the union | Only in this arm | Of those, two peptides or fewer |
|---|---|---|---|---|
| D6 | pkeep-ms8-q1-k300 | 3,513 | 97 | 89 (92 %) |
| D6 | retr-ms8-k300 | 3,557 | 141 | 137 (97 %) |
| CI-exploris | pkeep-ms1-q1-k300 | 7,437 | 626 | 477 (76 %) |
| CI-exploris | retr-ms1-k300 | 6,977 | 166 | 149 (90 %) |

On D6 the union differs by 44 groups, 1.2 %, not the 10 % the per-run average shows, and almost
every group either side gains or loses is a one or two peptide group. So the per-run drop is the
protein-FDR boundary moving under a longer precursor list, not evidence disappearing: the thin
groups fall below the cut in one run and survive in another.

On CI-exploris the same comparison is a clear gain, 460 groups net, and a quarter of the added ones
rest on three peptides or more.

### Orbitrap: the biggest gain of the three sets, and a quantitative cost

The cost check turned into the strongest result. CI-exploris is 6 Orbitrap DIA runs with a
mixed-species ratio ground truth, so it also measures quantitative accuracy.

| Set | Arm | Prec/run at matched FDP | FDP at 1 % q | PG/run | PG FDP | Ratio abs err | Wall | RSS |
|---|---|---|---|---|---|---|---|---|
| CI-exploris | main-ms1 | 48,578 | 1.02 % | 6,530 | 1.52 % | 0.495 | 130.5 | 54.1 |
| CI-exploris | retr-ms1-k300 | 48,305 | 1.04 % | 6,523 | 1.58 % | 0.497 | 196.5 | 80.3 |
| CI-exploris | **pkeep-ms1-q1-k300** | **54,937 (+13.7 %)** | 1.03 % | 6,826 (+4.6 %) | 1.66 % | 0.555 | 207.4 | 80.2 |
| CI-exploris | DIA-NN 2.7.0 | 53,520 | 0.28 % | 6,329 | 0.37 % | 0.221 | 19.3 | 26.5 |

13.7 % more precursors for 5.6 % more wall time and no extra memory, and at this decoy seed it is
the first andes arm on this set to reach DIA-NN's precursor count. Protein groups rise too, by
4.6 %, which is the opposite of what the same flag does on D6. The seed replicate below shows the
gain holds and the comparison with DIA-NN does not.

The cost is in the quantitative column. The mixed-species ratio error rises from 0.497 to 0.555,
about 12 % worse, against DIA-NN's 0.221. The section below shows that this is composition and not
a regression: on the same precursors in the same runs the two arms quantify identically.

So the flag now has four sets and a clear shape: a large gain on Orbitrap DIA, 7 to 9 % on sparse
diaPASEF over two seeds, almost nothing on dense diaPASEF, with a protein-group cost on D6 and no
quantitative cost once the comparison is matched precursor by precursor.

### The Orbitrap gain at a second decoy seed

Jobs 62408283 and 62408284 repeat the pair at decoy seed 7, graded by job 62490464
(`eval/pkS7/report.md`):

| Set | Arm | Prec/run at matched FDP | PG/run | Ratio abs err | Wall | RSS |
|---|---|---|---|---|---|---|
| CI-exploris, seed 7 | `retr-ms1-k300-s7` | 47,365 | 6,577 | 0.501 | 201.2 | 80.4 |
| CI-exploris, seed 7 | **`pkeep-ms1-q1-k300-s7`** | **52,540 (+10.9 %)** | 6,794 (+3.3 %) | 0.559 | 206.2 | 81.7 |
| CI-exploris | DIA-NN 2.7.0 | 53,520 | 6,329 | 0.221 | 19.3 | 26.5 |

The gain holds at a second seed: +10.9 % against +13.7 %, with the protein groups up 3.3 % and the
same small time and memory cost. Both seeds agree on direction and order of size, so the Orbitrap
gain is real.

One claim has to be narrowed. At seed 42 the keep arm passes DIA-NN on precursors (54,937 against
53,520); at seed 7 it does not (52,540 against 53,520). Both arms move together with the seed, so
the honest statement is that the keep arm reaches DIA-NN's precursor count on this set, not that it
passes it. The gain over the andes baseline is what the two seeds establish.

### D1, the third diaPASEF set: eight slices pass DIA-NN, the flag adds 1.4 %

| Set | Arm | Slices | Prec/run at matched FDP | FDP at 1 % q | PG/run | PG FDP | Wall | RSS |
|---|---|---|---|---|---|---|---|---|
| D1 | retr-ms1-k300 | 1 | 35,580 | 1.11 % | 7,380 | 1.00 % | 186.2 | 81.6 |
| D1 | retr-ms8-k300 | 8 | **72,932** | 0.97 % | 10,116 | 1.14 % | 198.8 | 166.1 |
| D1 | pkeep-ms8-q1-k300 | 8 | 73,927 (+1.4 %) | 0.97 % | 10,148 | 1.41 % | 210.9 | 165.8 |
| D1 | DIA-NN 2.7.0 | n/a | 69,267 | 0.31 % | 8,021 | 0.68 % | 79.2 | 44.9 |

D1 had never been measured at eight slices. Two findings come out of filling that hole (jobs
62288111 and 62354964).

First, eight slices **double** D1: 72,932 against 35,580 at one slice, for 7 % more wall time and
twice the memory, and that alone passes DIA-NN's 69,267 with 26 % more protein groups. Slicing is
worth more on D1 than on any other set measured.

Second, the keep rule adds only 1.4 % on top, for 6 % more wall time. D1 behaves like D8a, not like
D6, which completes the pattern: the rule pays where rows are lost at the per-scan cut and does
nothing where they are lost at the vote.

| Set | Class | Keep rule at depth 300 |
|---|---|---|
| CI-exploris | Orbitrap DIA | +13.7 % (and +7.0 % free at depth 100) |
| D6 | sparse diaPASEF, 0.75 to 15 ng | +6.9 %, +8.7 % at a second seed |
| D1 | dense diaPASEF | +1.4 % |
| D8a | dense diaPASEF, 400 ng | +0.5 % |

### Does the keep rule replace the expensive depth? No

The same flag at the default depth 100, so the only change against the Dec-25 baseline is the keep
rule (jobs 62306074, 62306075):

| Set | Arm | Depth | Prec/run at matched FDP | FDP at 1 % q | Wall | RSS |
|---|---|---|---|---|---|---|
| D8a | main-ms8 | 100 | 67,579 | 1.03 % | 43.9 | 96.6 |
| D8a | pkeep-ms8-q1 | 100 | 69,352 (+2.6 %) | 0.98 % | 46.7 | 96.6 |
| D8a | retr-ms8-k300 | 300 | 75,947 | 0.92 % | 67.7 | 177.7 |
| D8a | pkeep-ms8-q1-k300 | 300 | 76,356 (+0.5 %) | 0.91 % | 75.8 | 178.0 |
| D6 | main-ms8 (Dec 25 binary) | 100 | 18,676 | 1.24 % | 44.0 | 44.9 |
| D6 | pkeep-ms8-q1 | 100 | 19,194 | 1.10 % | 44.9 | 46.9 |
| D6 | retr-ms8-k300 | 300 | 20,628 | 1.01 % | 66.6 | 67.6 |
| D6 | pkeep-ms8-q1-k300 | 300 | 22,051 (+6.9 %) | 0.95 % | 72.3 | 72.9 |
| CI-exploris | main-ms1 | 100 | 48,578 | 1.02 % | 130.5 | 54.1 |
| CI-exploris | pkeep-ms1-q1 | 100 | **51,992 (+7.0 %)** | 1.11 % | 131.0 | 52.3 |
| CI-exploris | retr-ms1-k300 | 300 | 48,305 | 1.04 % | 196.5 | 80.3 |
| CI-exploris | pkeep-ms1-q1-k300 | 300 | 54,937 (+13.7 %) | 1.03 % | 207.4 | 80.2 |

The Orbitrap row is the striking one: at the default depth the keep rule is worth 7.0 % more
precursors and 4.0 % more protein groups (6,793 against 6,530) for **no extra wall time and slightly
less memory** (131.0 min and 52.3 GB against 130.5 and 54.1). It is a re-ranking of rows the search
already produced, so that is the cost it should have. Its ratio error rises in the same way,
0.534 against 0.495.

At depth 100 the rule is worth 2.6 % on D8a for 6 % more wall time and no extra memory, and the two
levers do not substitute for each other: the depth is still what buys the 12 % on D8a, and the rule
is what buys the 7 % on D6 on top of it. The D6 depth-100 row crosses a binary boundary (the
Dec-25 `main` build against the `pkeep` slot), so read it as indicative only.

#### Read as a 2x2, the same table refutes a prediction made on 29 Dec

The four cells above are a full 2x2 on each of three sets, so the keep's gain can be read at each
depth and the interaction between the two flags comes out of arithmetic already in the table:

| Set | keep at depth 100 | keep at depth 300 | depth alone, no keep | what the depth does to the keep |
|---|---|---|---|---|
| D8a, 8 slices, dense diaPASEF | +2.6 % | +0.5 % | +12.4 % | cuts it to a fifth |
| D6, 8 slices, sparse diaPASEF | +2.8 % | +6.9 % | +10.5 % | multiplies it by 2.5 |
| CI-exploris, 1 slice, Orbitrap | +7.0 % | +13.7 % | **-0.6 %** | doubles it |

The prediction written earlier on 29 Dec, from the peptide-length overlap study, was that the keep
and the depth should **approach the sum of their parts**, because the keep's gain shares only about
a fifth of its precursors with the depth's gain and gains at a median length of 14 where the depth
gains at 12. The D8a row refutes it on the very set the overlap study was run on: the keep delivers
+2.6 % alone and +0.5 % on top of the depth, so four fifths of the effect disappears even though
four fifths of the precursors it gains are not the ones the depth gains. **Low overlap between two
gains does not predict that the gains add.** The keep chooses the best row for each peptidoform out
of whatever pool reaches it, so raising the depth changes the choice itself, not only the set of
rows available to be chosen.

The CI-exploris row is the other half of the same lesson and it points the other way. The depth is
worth **-0.6 % on its own** there, which is why the depth draft calls it a diaPASEF flag, but it
is what takes the keep from +7.0 % to +13.7 %. On this set the deeper candidate pool is pure cost
until something downstream can use it, and the keep is that thing. So "the depth does nothing on
Orbitrap" is true only of the depth alone, and the depth draft now says so.

Two honest limits on this reading. First, every depth-100 row crosses a binary boundary, the Dec-25
`main` build against the `pkeep` slot, not only the D6 one as this page said before, so the size of
each interaction is indicative. Second, the depth-300 keep cell moves with the decoy seed on
CI-exploris, +13.7 % at seed 42 and +10.9 % at seed 7. Taking the worse seed, the interaction there
shrinks from 2.0x to 1.6x but keeps its sign, so the direction survives the worst pairing available.
The clean pair that removes the binary boundary is queued: `pkeep-ms8-q1` and `pkeep-ms8-q0` on D6
at the default depth, both from slot `kod2` (commit `760c3fc6`), which is one binary with the keep
as a switch, so the only difference between the arms is the flag.


### The quant cost is composition, not degradation

`eval/pkeep_quant_shared.py` (jobs 62408519 and 62409224) recomputes `eval_bench.quant` for both
arms over the **same cells** of the ratio matrix, the 289,268 (run, precursor) pairs that both arms
quantify at q <= 0.01, so neither arm can gain or lose from finding a precursor in more runs.

| Arm | Precursors in the matched matrix | Ratio abs err | CV | Human median log2 | Yeast | E. coli |
|---|---|---|---|---|---|---|
| pkeep-ms1-q1-k300 | 44,013 | **0.4885** | 0.1970 | 0.123 | -2.610 | 1.846 |
| retr-ms1-k300 | 44,108 | **0.4932** | 0.1968 | 0.129 | -2.605 | 1.813 |

On the same precursors in the same runs the two arms are the same, and the keep arm is marginally
better on the error. So the headline rise from 0.497 to 0.555 is **composition**: the extra 13.7 %
of precursors are dimmer, their ratios are noisier, and a median over a larger and harder set is
higher. It is not a quantitative regression.

An earlier draft of this section guessed a mechanism instead of measuring one: that the rule keeps
rows flattered by a co-eluting interference, so their quantities would be worse. The cell-matched
test refutes that. The guess also pointed at a code change (split identification from
quantification) that is now unnecessary, which is the useful part of checking first.

The first attempt at this test intersected on the precursor key alone and reported 0.537 against
0.497, which looked like a real degradation. It was not: the arm that finds a precursor in more runs
fills more cells of the same key's row, so the composition difference came back through the runs
axis. Only the cell intersection answers the question.

### Branch state

`exp/dia-peptide-keep` at `f946d28e` passes the whole workspace test suite (30 test binaries, no
failures), the andes structure ratchets, and clippy both with the benchmark features and with the
default ones (the slot build runs both, the two lint runs GitHub CI does). The flag is hidden and
off by default.

Nothing is left before proposing it. Four sets, two decoy seeds on each of the two sets that the
flag helps most, and both costs answered: the quant cost is composition, and the D6 protein-group
cost is the one-peptide tail. The pull request body is drafted in
`docs/benchmarks/results/pr654/pkeep-pr-draft.md`.

## The next lever: nominate by predicted mobility

The MS1 gate already carries a mobility term. `dia_slice_mobility` in
`crates/search/src/engine/ms1.rs` widens the slice's 1/K0 range by a learned margin and
`dia_ms1_has_at` requires the candidate's monoisotopic MS1 peak to sit inside it. That is a gate on
**measured** mobility, and on a 400 ng HeLa run almost every m/z has some MS1 peak inside the band,
so it hardly narrows the candidate set.

What has never been tried is the **predicted** 1/K0 of the candidate peptidoform as a nomination
gate: a peptide whose predicted mobility lies outside the slice's band cannot be in that spectrum,
whatever peaks the window holds. `main-diapasef-20261226.md` reports that `--predict im` changes
nothing, and that is not the same claim: there the CCS prediction only feeds the two `p2_im_*`
rescoring columns. Using it to cut candidates before the vote is a different use of the same
number, and the vote is the stage the D8a null result points at.

The RT model already prices 6.1 million peptidoforms in 2.4 s and `andesccs` already predicts 1/K0
for all 5.5 million precursors, so the prediction itself is not the cost.

### Sizing the gate from the logs, before writing any of it

The gate is only worth building if the prediction is sharp against the width of a mobility slice.
Both numbers are already in the D8a `main-ms8-im` logs.

| Quantity | D8a value |
|---|---|
| Median window mobility span | 0.319 1/K0 (wide m/z windows 0.58) |
| One slice at `--dia-mobility-slices 8` | 0.040 1/K0 (wide windows 0.073) |
| Predicted against measured 1/K0, extract stage | slope 1.0027, sigma **0.0177** 1/K0, 64,523 pairs |
| Same, pass-2 search stage | slope 0.8649, sigma 0.0420 1/K0, 174,956 pairs |
| MS1 gate mobility margin, learned | 0.0199 1/K0 |

Take the extract-stage number as the honest one: its slope is 1.00 and its anchors are the run's
64,523 confident targets. The search-stage fit uses a looser anchor set, 175 k rows, and both its
slope (0.865) and its sigma (0.042) are bent by anchors whose measured apex is itself wrong.

At sigma 0.0177 a three-sigma two-sided gate is plus or minus 0.053 1/K0. A candidate is admitted
when its predicted 1/K0 falls in the slice widened by that margin, so the admitted share of a
window's peptidoforms is about (0.040 + 0.106) / 0.319, which is 46 %, and about 31 % in the wide
windows. That is a two to three times narrower contest at a loss under 1 %, and unlike depth it cuts
on an axis the vote does not use at all. It is worth building.

Two cautions. The mobility slice of a precursor is already predicted in pass 2 for charge siblings
(`placed by predicted 1/K0`, the same calibration), so the pieces exist, but a pass-1 gate needs its
calibration before pass 1 has run. The MS1 gate's margin is already learned from calibration anchors
in exactly that position, so the stage order supports it. Second, the sizing above holds for the
400 ng HeLa set; D6 has a sharper prediction (sigma 0.0097 to 0.0126) and is not where the gate is
needed.

### Where it goes: the vote already has the hook and a template

The code reading says this is a copy of a path that already works, not new machinery.

- `ChunkFragmentIndex::query_where` takes `keep: &dyn Fn(f64) -> bool` and applies it as
  `keep(self.form_mass[id])` **before** `select_top_k`, so a gate there cuts candidates before the
  depth cut rather than after it. Widening that closure to take the form id as well is all the
  plumbing the gate needs.
- The vote already carries a per-form predicted retention time:
  `form_rt_min: Vec<OnceLock<f32>>`, filled lazily on first use by `form_rt`, which recovers the
  peptide from `form_record` and prices it through a `FormRtSource` (ONNX session plus cache). A
  `form_k0` built the same way is a direct analogue, and the RT version is proof the lazy per-form
  cost is affordable.
- The RT term only **ranks** the vote cut (`rt_key` adds a penalty to the vote count). A mobility
  gate can **exclude**, because a predicted 1/K0 three sigma outside the slice is a statement about
  physics, not a preference.
- `Predictors::predict_k0(forms, items)` already prices (peptidoform, charge) pairs and
  `has_ccs()` already reports whether `--predict im` gave a CCS model.

So the branch is: a `FormK0Source` beside `FormRtSource`, a `form_k0` table beside `form_rt_min`, an
id-aware `keep`, and a hidden `--dia-pred-mobility-sigmas K` that is off by default. The margin
starts fixed and can later be learned from the calibration anchors the way the MS1 gate's 0.0199
1/K0 margin already is.

The search crate needs no ONNX dependency for this. `FormRtModel` is
`dyn Fn(&Peptide) -> f32 + Send + Sync`, a closure the andes binary supplies, so the mobility
version is `dyn Fn(&Peptide, u8) -> f32` over a table `andesccs` has already filled.

### Built: `--dia-pred-mobility-margin`

Branch `exp/dia-pred-mobility` (singjc/andes), commit `a54f0680`, worktree `andes-predim`, cluster
slot `predim`. The flag is hidden and off by default.

- `FormK0Model` is the bundled andes-ccs net (`ANDES_CCS_WEIGHTS`, already in the binary), priced
  per peptidoform and charge and converted with `ccs_to_k0`, so the gate needs no `--predict im`
  and no ONNX session.
- `ChunkFragmentIndex::form_k0` caches a form's predicted 1/K0 in a `OnceLock` exactly as
  `form_rt_min` caches its predicted RT, and `query_where`'s keep closure now reads the form id.
- The gate widens the scan's own mobility slice (`slice_k0`, no learned margin) by the flag's
  value. A form the model cannot price keeps its place, so the gate never spends evidence it
  cannot judge.
- One test, `predicted_mobility_gate_keeps_only_the_forms_inside_the_band`: a form inside the band
  survives, a form outside it is not nominated, a NaN prediction survives.
- The runner takes the margin as a `-g<MIL>` suffix in thousandths, so `predim-ms8-g50-k300` is a
  0.050 Vs/cm2 margin at depth 300.

The first arm is D8a at depth 300 with a 0.050 margin, against `retr-ms8-k300` (75,947 at 0.92 %).
The prediction is for more precursors at a lower cost, because the gate removes candidates rather
than adding work, but the same reasoning predicted a gain for frame merging and was wrong, so the
number decides.

### Result at a 0.050 margin: NEGATIVE on both sets

Jobs 62187117 (D8a) and 62187161 (D6), same binary, same resources, graded into `r96/eval/predim/`.

| Set | Arm | Prec/run at matched FDP | FDP at 1 % q | PG/run | PG FDP | Wall | RSS |
|---|---|---|---|---|---|---|---|
| D8a | retr-ms8-k300 | 75,947 | 0.92 % | 7,421 | 1.60 % | 67.7 | 177.7 |
| D8a | predim-ms8-g50-k300 | 70,406 (-7.3 %) | 0.93 % | 7,394 | 1.42 % | 61.1 | 169.6 |
| D6 | retr-ms8-k300 | 20,628 | 1.01 % | 3,270 | 1.34 % | 66.6 | 67.6 |
| D6 | predim-ms8-g50-k300 | 18,540 (-10.1 %) | 1.03 % | 3,221 | 1.11 % | 60.9 | 57.1 |

Cheaper and worse, on both sets. The gate fires (the run log carries
`mobility gate: ... widened by 0.0500 Vs/cm2`) and the search is about 10 % faster, so it is
removing candidates, but it removes real precursors with them.

### What the loss says, and the design error it exposes

The PIN after the per-scan cut is almost the same size (11.02 M rows against 11.10 M on D8a, 0.7 %
fewer), and the whole run is only 10 % faster, so the gate did **not** cut the candidate pool two to
three times as the sizing predicted. A small cut that costs 7 to 10 % of the identifications is the
signature of a gate aimed slightly off target, not of a contest that was too crowded to judge.

The design error is visible in the code as written: the gate compares the **raw** predicted 1/K0 to
the measured mobility slice. Every other consumer of this prediction calibrates it per run first
(`K0Calibration`, `a * pred + b`), and the pass-2 fit on this very run reports a slope of 0.865 with
an offset of +0.164. A slope that far from 1 shifts a prediction by up to about 0.1 1/K0 at the
ends of the mobility range, which is more than twice the margin and more than two slices. The gate
was therefore rejecting correct precursors whose raw prediction sat outside a band their calibrated
prediction would have landed in.

The sizing section above took the extract-stage slope of 1.0027 as the honest one. On the question
it was asked, the width of the prediction's spread, that was right. For the question the gate asks,
where the prediction sits relative to the slice, it was the wrong number: that fit is made after
pass 1 on the run's own confident targets, so it cannot describe where an uncalibrated prediction
falls before pass 1.

Arms 62256719 (D8a) and 62256720 (D6) widen the margin to 0.100, which is wide enough to swallow the
bias. If the loss goes away there, the diagnosis is confirmed: the gate needs a calibration, not a
different idea. If a 0.100 margin still loses precursors, the physics assumption itself is wrong and
the branch is a negative result end to end.

### A 0.100 margin changes nothing, so the bias reading is wrong too

| Set | Arm | Prec/run at matched FDP | FDP at 1 % q | Wall | RSS |
|---|---|---|---|---|---|
| D8a | retr-ms8-k300 | 75,947 | 0.92 % | 67.7 | 177.7 |
| D8a | predim-ms8-g50-k300 | 70,406 (-7.3 %) | 0.93 % | 61.1 | 169.6 |
| D8a | predim-ms8-g100-k300 | 70,458 (-7.2 %) | 0.93 % | 66.4 | 169.8 |
| D6 | retr-ms8-k300 | 20,628 | 1.01 % | 66.6 | 67.6 |
| D6 | predim-ms8-g50-k300 | 18,540 (-10.1 %) | 1.03 % | 60.9 | 57.1 |
| D6 | predim-ms8-g100-k300 | 18,408 (-10.8 %) | 1.05 % | 63.4 | 58.0 |

Doubling the margin moved the result by 52 precursors on D8a and by -132 on D6, which is noise. A
bias of up to 0.1 1/K0 would have been swallowed by a 0.1 margin, so the calibration reading in the
section above is refuted by its own test. That is the third hypothesis this file has had to
withdraw, after the single-frame reading and the pool-capacity reading.

A loss that does not care how wide the band is cannot be a loss of candidates near the band's edge.
Either the rejected precursors sit far outside the band, or the gate is not what costs them. Arms
62282856 and 62282857 settle that with the control this file should have run first:
`-g1000`, a margin of 1.000 1/K0, which is wider than the whole acquisition range, so every form the
model can price is admitted. If that arm reproduces `retr-ms8-k300`, the loss is genuinely the
mobility test and the question is which precursors fall far outside their slice. If it still loses
precursors, the gate's presence costs them through some other path and the mobility test is
innocent.

### The control acquits the code and convicts the idea

| Set | Arm | Prec/run at matched FDP | FDP at 1 % q | Wall | RSS |
|---|---|---|---|---|---|
| D8a | retr-ms8-k300 | 75,947 | 0.92 % | 67.7 | 177.7 |
| D8a | predim-ms8-g1000-k300 (admit all) | 75,825 (-0.2 %) | 0.82 % | 67.0 | 176.1 |
| D6 | retr-ms8-k300 | 20,628 | 1.01 % | 66.6 | 67.6 |
| D6 | predim-ms8-g1000-k300 (admit all) | 20,208 (-2.0 %) | 1.21 % | 66.6 | 63.5 |

With a 1.000 1/K0 margin, wider than the whole acquisition range, D8a returns to the baseline within
0.2 %. The gate's machinery costs nothing. What costs 7 % is the mobility test itself, so the
rejected precursors really do sit far outside their slice.

### Why: the prediction's error is the size of a slice

`eval/d8a_im_err.py` (job 62304607) reads the `main-ms8-im` study PIN, where `p2_im_err` is each
row's `|measured apex 1/K0 - calibrated predicted 1/K0|` in units of the run's own spread
(0.0420 Vs/cm2), and keeps the 55,037 confident target rows at q <= 0.01.

| Quantile of confident identifications | Distance from its own prediction |
|---|---|
| 50 % | 0.0275 1/K0 |
| 75 % | 0.0536 1/K0 |
| 90 % | 0.1006 1/K0 |
| 95 % | 0.1464 1/K0 |
| 99 % | 0.3231 1/K0 |

6.7 % of confident identifications are more than 0.1 1/K0 from their own calibrated prediction,
which is the 7.2 % the gate cost on D8a. The loss is explained.

The median error, 0.0275, is already two thirds of a mobility slice (0.040), and one in ten real
identifications is two and a half slices away. A gate that keeps 97 % of real identifications needs a
band of about plus or minus 0.15, which admits roughly four slices of eight and so cuts almost
nothing. There is no setting of this flag that both keeps the evidence and narrows the contest.

This also withdraws the "inflated sigma" claim made earlier in this file. The pass-2 fit's 0.042 was
not bent by bad anchors: it is the spread the identifications actually show. The extract-stage
0.0177 describes a different apex measurement on a smaller anchor set, and taking it as the honest
one was the mistake that made this lever look affordable.

### Verdict

`--dia-pred-mobility-margin` is a negative result end to end and stays off. The branch is kept for
the measurement, and for the `form_k0` plumbing, which would become useful the day the CCS
prediction is about three times sharper. The D8a nomination problem is still open, and the next idea
for it has to come from evidence sharper than a mobility slice.

## The next lever: how much the RT term weighs in the two cuts

Branch `exp/dia-rt-vote-weight` (commit `bb0cfbd5`) adds a hidden `--dia-rt-penalty-weight W`.
This section states the reading before the arms run.

The RT term is `-W * z^2` with `z = |measured - predicted RT| / sigma` capped at six sigma
(`rt_penalty` in `crates/search/src/dia.rs`, `W = 0.5`), so it can cost a candidate up to 18 points.
It is added in two places that both run before any rescoring:

| Cut | Rank key | Scale of the evidence in that key |
|---|---|---|
| the vote cut (`rt_key`, `crates/search/src/fragments/index.rs`) | matched fragment count plus the RT term | the dropped D8a precursors match 9 to 11 fragments, the best row at their scan matches 16 |
| the per-scan cut (`add_rt_term`, `crates/andes/src/bin/andes/dia.rs`) | `z(RawScore) + z(spectral angle)` plus the RT term | two z-scores, so the whole spread of the fragment evidence is about six points |

That arithmetic is the reading. In the per-scan cut the RT term is larger than all the fragment
evidence it competes with: a candidate three sigma from its predicted RT loses 4.5 points, and a
candidate without a usable apex gets the full 18. In the vote cut it can outweigh a complete
fragment match. `d8a_scan_rank.py` already showed 5,582 of the dropped precursors absent at their
own best scan although their matched-ion count beats the weakest row that survived there, which is
what a cut dominated by a non-evidence term looks like.

The flag sets the weight in both cuts at once, so a single arm answers whether the RT term costs
these rows anywhere. If it pays, a follow-up splits the two cuts to say which one. The arms are
`retr-ms8-w0-k300` (no RT term in either cut) and `retr-ms8-w250-k300` (half of today's weight) on
D8a, against `retr-ms8-k300`, and the same pair on D6, since the keep experiment showed the two
sets lose rows in different places.

This is also the test of the opposite reading. The RT term earns its keep in the scoring, which is
the lesson of OpenSWATH and the mProphet line of work, so a large loss at `w0` would say the cuts
need it as much as the scoring does, and that the dropped precursors are not where this file has
been looking.

### Result: the RT term is load-bearing in the cuts

Slot `rtw` at commit `3706224e`, binary sha `ef2390adfb88759d...`, jobs 62447714, 62447715 and
62447716 on the same AMD EPYC 9555 nodes with 96 threads and 400 GB, graded by jobs 62486282 and
62486283. Precursors for each run at a paired entrapment FDP of at most 1 %:

| Set | Arm | Prec/run | Change | PG/run | Wall (min) |
|---|---|---|---|---|---|
| D8a | `retr-ms8-k300` (weight 0.5) | 75,947 | | 7,421 | 67.7 |
| D8a | `retr-ms8-w250-k300` | 75,153 | -1.0 % | 7,370 | 66.1 |
| D8a | `retr-ms8-w0-k300` | 57,423 | **-24.4 %** | 6,963 | 67.5 |
| D6 | `retr-ms8-k300` (weight 0.5) | 20,628 | | 3,270 | 66.6 |
| D6 | `retr-ms8-w0-k300` | 17,103 | **-17.1 %** | 3,077 | 66.9 |

So the opposite reading is the right one. The RT term is not a tax the dim precursors pay, it is
what makes the cuts pick the right row at all: without it a quarter of the identifications on
D8a disappear, and a sixth on D6. Run time and memory do not change, so nothing else moved.

One limit of this arm: the flag moves both cuts together, so the loss says the term is needed
somewhere in the two, not that each cut needs it. Splitting the weight into two flags would say
which, and there is no reason to spend that run while the answer is this one-sided.

Halving the weight is nearly free (-1.0 %) and gains nothing, which says the cut is not sitting on a
knife edge at 0.5 either. There is no setting of this one number that keeps the ranking and admits
the dropped precursors.

The reasoning error is worth naming. The arithmetic was right: the term does reach -18 against a
re-rank score whose evidence spans about six points. What the arithmetic cannot say is how often
that matters, and for which rows. A large penalty applied to the rows that deserve it is a good
ranking, not a broken one. The same mistake as the mobility gate, in a new place: a number that
looks too big next to the evidence is not by itself a measurement of harm. The way to ask this
question properly is per row, on the dropped precursors, not per arm.

### Verdict

`--dia-rt-penalty-weight` is a negative result and stays off. The branch is kept for the measurement
and because the knob makes the term's weight testable in one place instead of two literals. The
nomination problem is still open, and both of the last two levers failed the same way, by moving a
global setting instead of separating the dropped precursors from the rows that beat them.

## What the focused search cannot answer: the score of a row in the full contest

The next question after the two failed levers is per row: of the rows the full run kept at the
dropped precursor's own best scan, how many carry less fragment evidence and win anyway, and do
they win on retention time? `eval/d8a_scan_split.py` (jobs 62490838, 62491105 and 62491475) joins
the focused row of each dropped precursor with the full run's rows at the same scan to ask it.

It refuses to answer, and the refusal is the result. The script first checks that the two searches
score the same row the same way, on the precursors both tools keep at the same scan. They do not:

| Check | Value |
|---|---|
| shared rows matched on scan and peptidoform | 254 |
| median \|RawScore full - RawScore focused\| | 3.33 |
| q90 | 12.79 |
| spread of RawScore in the full run | 14.12 |
| rows where the two agree to a hundredth | 0.0 % |

Not one row of 254 scores the same, and the typical difference is a quarter of the score's whole
spread. The code says why. `fuse_strong_score` in `crates/scoring/src/psm/strong.rs` is
`intensity_signal` less a null term built from `chance_match_surprise`,
`mass_competition_evidence`, `candidate_rank_entropy` and `listwise_score_gap`. Three of those four
are properties of the candidate pool of that spectrum, not of the match. A search over a
27,650-peptide database gives a row a different pool, so it gives the row a different RawScore by
construction.

So the focused search is a sound instrument for one question and not for another. It can say that
the evidence for a dropped precursor exists in the file and in the spectra andes builds, which is
what the sections above use it for, keyed on presence. It cannot say what that row would have
scored against the full contest, so it cannot say what beat it or why. Every per-row claim about
the cut needs instrumentation inside one run, not a join between two.

That also bounds the cheapest version of the per-row experiment. Raising `--top-n` to the retrieval
depth would put the whole nominated pool in the PIN and answer the question directly, but the D8a
PIN is 8.9 GB at ten rows a scan, so 300 rows a scan is about 270 GB for one run, against 6.1 TB
free on the benchmark filesystem. A debug dump restricted to a list of target precursors is the
way to ask it.

### A process error the slot build caught

A new CLI flag has to be declared in three places beyond `options.rs`: the `HIDDEN` list in
`crates/andes/src/bin/andes/cli/tests/help.rs`, a row in `crates/andes/src/bin/andes/params.rs`
(`Section::CliOnly` for an experiment knob, which is also what exempts it from needing a config
key), and the `SearchParams` literals in the `output` tests. The rt-weight branch missed all three,
and the slot build's test stage named each one. The pred-mobility branch missed the two lists too
and nobody noticed, because the release binary still builds and only `cargo test` fails; its arms
are unaffected, and the lists are now filled in on that branch as well. Local
`cargo test -p <one crate>` is not enough for a new flag.

## What to do next, from what every arm says

The mobility work has a clear shape now, and three of its four forms are refuted.

| Idea | Form | Measured | Verdict |
|---|---|---|---|
| Mobility slicing | split each window's scan range into N spectra | 1.9 to 2.4 times the precursors at an unchanged FDP | **works, memory bound** |
| Predicted 1/K0 as a gate | `--dia-pred-mobility-margin` on the vote cut | D8a -7.3 %, D6 -10.1 %; even "admit all" is -0.2 % and -2.0 % | refuted |
| Predicted against measured 1/K0 as a feature | `--predict im` pass-2 column | `main-ms8-im` 67,755 against `main-ms8` 67,579, +0.3 %; at one slice -0.2 % | flat |
| Per-fragment mobility as features | `--dia-fragment-mobility` | D6 -5.6 % at matched FDP, D8a flat for 10.7 GB | refuted |

So the one mobility lever that pays is the one that costs memory, and the ones that cost nothing do
not pay. Slicing works because it separates the interferer in the data; a column that describes
mobility does not, because at one slice the mean 1/K0 of a weak fragment follows whatever dominates
its window.

That points the next work at two places, in this order.

1. **Make the memory of slicing independent of N.** At eight slices D8a reads 1,424,520 spectra
   against about 178,000 at one slice, and the search holds the slices together, so sixteen slices
   exceeds 400 GB on every set but the lightest. The payoff is already measured and needs no new
   science: sixteen slices adds 7 % over eight on D6, and eight slices is worth 1.9 to 2.4 times one
   slice everywhere. Measure where the N multiplier lands first (spectra, candidate pool, or PIN
   buffer), because the three have different fixes.
2. **Then the ranking gap, with evidence of elution rather than more mobility columns.** After the
   keep rule, 48.3 % of DIA-NN's CI-diapasef precursors sit in andes's PIN below the cut and 9.4 %
   are missing, and on D8a it is 34,684 against 3,708. The rows are there. What separates them is
   dim and short: median DIA-NN quantity 36,680 against 107,100, and 59 % of the never-scored set is
   nine residues or fewer against 16 % of the shared set. Those are the rows that a co-elution and
   peak-shape score addresses, which is the part of the OpenSWATH and mProphet model that andes does
   not yet have.

What not to do: more retrieval depth (the pool already substitutes rather than adds), a bigger
per-scan cut (-3.7 % on D6), and a fourth mobility column.

### Open arms

Jobs 62884377 and 62884378 run `retr-ms4-k300` and `pkeep-ms4-q1-k300` on CI-diapasef, which is the
first time the depth and the keep flag meet mobility slicing on this set. Four slices, not eight,
because eight already needs 247 GB at depth 100 and depth 300 raises the pool. The question is
whether the two flags still pay once slicing has done its part, since both of them and slicing act
on the same interference.

### Answered: the keep still pays over slicing, and slicing dwarfs both flags

Graded by job 62997371 (`r96/eval/dpms4.json`), median over the six runs at the largest q whose
paired entrapment FDP is 1 % at most:

| Arm | Prec/run at matched FDP | FDP | Wall (h) | Peak RSS (GB) | Share of DIA-NN |
|---|---|---|---|---|---|
| `retr-ms1-k300` | 34,272 | 0.88 % | 6.64 | 112.9 | 36.4 % |
| `pkeep-ms1-q1-k300` | 35,408 (+3.3 %) | 0.93 % | 7.36 | 117.7 | 37.7 % |
| `retr-ms4-k300` | **58,476 (+70.6 %)** | 0.92 % | 6.45 | 118.8 | 62.2 % |
| `pkeep-ms4-q1-k300` | **59,597 (+1.9 % over it)** | 0.93 % | 6.74 | 125.9 | 63.4 % |
| DIA-NN 2.7.0 | 94,038 | 0.79 % | 2.70 | 46.3 | |

Three things follow, and the third was a surprise.

First, the keep rule still pays once slicing has done its part, +1.9 % against +3.3 % without it. The
two act on the same interference and overlap, but they do not replace each other. So the PR's gain
is not an artefact of an unsliced arm.

Second, slicing dwarfs both flags on this set: +70.6 % against the keep's 1.9 to 3.3 % and the
depth's 7.5 %. Four slices alone takes CI-diapasef from 36 % to 62 % of DIA-NN. That is the ranking
of the work: slicing first, flags second.

Third, four slices at depth 300 cost **118.8 GB and no more wall time than one slice**. The sweep
that set the memory expectation measured 151 GB at four slices and 247 GB at eight, at depth 100, on
older code. The perf work that landed on main since then has cut the memory of slicing enough that
the arm this page called too expensive may now fit. So the claim that eight slices needs 247 GB is
stale, and the arm is worth trying rather than assuming: jobs 62999433 and 62999438 run
`retr-ms8-k300` and `pkeep-ms8-q1-k300` on CI-diapasef.

### Answered: the keep holds on a second decoy seed on D8a

Graded by job 62997373 (`r96/eval/d8aseed.json`). D8a is the set where the keep pays least, so it is
the one where a second seed could most easily turn the sign:

| Seed | Baseline | With the keep | Change | FDP baseline / keep |
|---|---|---|---|---|
| 42 | 76,332 | 76,746 | +0.54 % | 0.92 % / 0.91 % |
| 7 | 76,673 | 77,356 | **+0.89 %** | 0.85 % / 0.85 % |

The second seed agrees in direction and size, at an equal measured FDP. D8a now has two seeds, which
leaves CI-astral and CI-diapasef as the sets measured once.

## The change that would actually improve the DIA workflow

Both flags of the two pull requests are hidden and off, so neither improves a single run for a single
user until it is defaulted. What each one buys on its own is reachability, not identifications:
before `--fragment-index-top-k` no setting of andes could reach a candidate the index vote drops,
and before `--dia-keep-per-peptide` no setting could reach a row the per-scan cut drops. That is
worth having and it is not an improvement.

The change that is an improvement is already in `main` and set to the wrong value.
`--dia-mobility-slices` defaults to **1**, and 1 sums a whole isolation window's mobility range into
one spectrum, which throws the TIMS dimension away. The measured cost of that default on CI-diapasef
is 34,272 precursors a run against 58,476 at four slices, so the default costs **41 % of what the
search could find**, at no extra wall time and 6 GB. No hidden flag in either pull request is worth a
tenth of that.

### And N does not have to be a chosen number

The slice count can be derived from two quantities the run already measures.

| Quantity | Where it comes from | D8a value |
|---|---|---|
| Window mobility span | the isolation window's own TIMS scan range | 0.319 1/K0 (0.58 in the wide m/z windows) |
| Mobility width of a real ion | learned per run from the confident anchors, as the MS1 gate's margin already is | 0.0199 1/K0 from 1,532 anchors |

Slicing a window below the width of an ion gains nothing, since the ion then spans several slices,
and slicing above it leaves co-isolated peptides together. So the slice count the data asks for is
the span divided by the width, which on D8a is 0.319 / 0.0199, about 16.

That derivation lands on the arm the sweep already found best: at sixteen slices a slice is 0.020
1/K0 wide, which is the measured ion width, and sixteen slices is the only arm that beat eight on the
one set where it could run (D6, +7 %). Eight slices puts a slice at 0.040, about twice the ion width,
which is why eight gains most of the available ground and sixteen adds a little more.

Neither number is fitted on this harness. The numerator is a property of the acquisition scheme in
the file and the denominator is measured from the run's own identifications, in the same way and
from the same anchors as the mobility margin the MS1 gate already learns. The derived count would
also adapt to the wide m/z windows, which span 0.58 1/K0 and therefore want more slices than the
narrow ones, something a single global N cannot do.

The open question is cost, not correctness, and the stale figure has to be remeasured before this is
proposed: four slices at depth 300 now costs 118.8 GB where the old sweep measured 151 GB at depth
100, so the memory wall that stopped sixteen slices may have moved. Jobs 62999433 and 62999438 are
the first test of that.

### The denominator I proposed is circular, and the proposal needs a different one

The paragraph above says the ion width can come from the MS1 gate's learned margin. That is wrong,
and reading the margin off every stored run says so:

| Set | Learned margin at eight slices | at one slice |
|---|---|---|
| D8a | 0.0218 1/K0 | **0.0000** |
| D6 | 0.0048 to 0.0064 | 0.0051 |
| D1 | 0.0374 to 0.1029 | **0.0000** |
| CI-diapasef | 0.0374 to 0.0427 | **0.0000** |

The margin is the quantile 0.9 of an anchor's MS1 peak distance **from its mobility slice**, so it
is measured against the slicing in force. At one slice the slice is the whole window and almost
nothing lies outside it, which is why three of the four sets read 0.0000 there. Dividing a window
span by that quantity would set the slice count from a number that the slice count itself produced.

So the shape of the derivation stands, slice a window to the width of a real ion, and its
denominator does not. andes does not currently measure the 1/K0 peak width of a confident precursor:
the nearest quantities are this slice-relative margin, the fragment-mobility branch's pair sigma of
0.003 1/K0, and `d8a_im_err.py`'s distance from a *predicted* 1/K0, which is prediction error rather
than peak width. Measuring the mobility full width at half maximum of the run's confident precursors
is the prerequisite, and it is a small measurement on the anchors the calibration pass already finds.
Until it exists, a derived slice count has no denominator.

### Measured: one global slice count cannot be right, because the windows differ threefold

Job 63014849 reads `DiaFrameMsMsWindows` and the 1/K0 acquisition range of every diaPASEF set
(`scripts/winspan.sbatch`), which gives the numerator on all four:

| Set | Windows | 1/K0 range | Scans | Median window span | A slice at N=8 | at N=16 |
|---|---|---|---|---|---|---|
| D8a | 24 | 0.602-1.601 | 927 | 0.3071 | 0.0384 | 0.0192 |
| D6 | 33 | 0.640-1.450 | 944 | **0.1261** | 0.0158 | 0.0079 |
| D1 | 32 | 0.702-1.451 | 910 | **0.3741** | 0.0468 | 0.0234 |
| CI-diapasef | 32 | 0.702-1.451 | 910 | 0.3741 | 0.0468 | 0.0234 |

The window span varies by three times across the four sets, so one global `--dia-mobility-slices N`
gives a slice of 0.0158 1/K0 on D6 and 0.0468 on D1 for the same N. If the useful slice width is a
property of the ion rather than of the method, then no single N can be right for both, and the
sets disagree in the direction the measurement predicts: D6, whose slices are already the finest at
N=8, is the set where N=16 added the least (+7 %), while D8a and D1, whose slices are three times
coarser, are the sets that were still gaining when the memory ran out. CI-diapasef and D1 are the
same acquisition, which is why their rows match.

That is the argument for deriving the count per run rather than defaulting it, and it holds without
the denominator: the numerator alone shows a global N cannot serve four sets.

One attempt at the denominator failed and is recorded so nobody repeats it. Job 63014777 counted how
many distinct `spec_id` values each peptidoform and charge has in a stored eight-slice pass-2 table,
on the reasoning that slices overlap by half so a narrow ion appears in one or two. Every precursor
came back with exactly one, and the row count equals the group count, so the key is unique per row
and the query measured nothing. The pass-2 table also carries no mobility column, so the width has
to come from the raw frames or from a diagnostic inside andes.

### Measured: the depth cut is not a tie, so a tie rule cannot replace the flag

Job 63014298 instruments the vote cut itself (`scripts/votecut.sbatch`, branch `diag/dia-vote-cut`),
on the 400 ng HeLa run at one slice. After 400,000 spectra:

| Quantity | Value |
|---|---|
| Spectra whose candidate list was longer than the depth | 399,108 of 400,000 (**99.8 %**) |
| Candidates dropped tied with the last one kept | 35.4 M, **88.8 a spectrum** |
| Candidates dropped strictly weaker | 62.2 **billion**, 155,900 a spectrum |
| Share of the dropped that are ties | **0.1 %** |
| Spectra whose cut lands inside a tie | 395,184 (99.0 % of the bound ones) |
| Mean matched-ion count at the cut, and of the best candidate | 18.66 of 23.21 |

Two readings follow, and they point opposite ways.

A tie rule is **not** the whole fix. Nearly every cut lands inside a tie, but the ties are 0.1 % of
what the cut discards. The candidates a depth of 300 reaches are therefore strictly weaker on the
vote, not tied, which is exactly what the short-peptide bias predicts: a peptide of nine residues
cannot reach the matched-ion count of a long one, so it sits below the cut rather than level with it.
So `--fragment-index-top-k` cannot be retired by keeping ties, and the vote's own ranking is the
thing to change.

A tie rule is still worth measuring on its own, because 88.8 tied candidates a spectrum against a
depth of 100 is not a small rule: it would nearly double the pool, per spectrum, with no number in
it. It sits between depth 100 and depth 300 by construction and costs nothing where a window is
sparse.

The cut also sits high on the vote distribution, at 18.66 matched ions against the best candidate's
23.21, which is 80 % of the best. The `--fragment-index-vote-ratio` arms used 0.50, which admits
everything down to half the best vote, far below where the cut already sits. That is a third reason
that flag behaved as it did, beside its cap and its arbitrary ratio.

#### Confirmed at the depth the proposal uses

The k300 arm of job 63014298 logged nothing, and the reason was a fault of my own: the report sat
after an early return that a deep pool takes for most spectra, so the counter stepped over its
200,000-spectrum interval and never printed. With the report moved to the first line of the record
(`0c0454f8`), job 63032038 gives the same answer at depth 300:

| depth | spectra at the depth | cuts inside a tie | ties as a share of the discards | vote at the cut | best vote |
|---|---|---|---|---|---|
| 100 | 99.8 % | 99.0 % | 0.1 % | 18.66 | 23.21 |
| 300 | **99.2 %** | 99.7 % | **0.1 %** | 17.60 | 23.20 |

At a depth of 300 the index still returns more than 300 candidates for 99.2 % of spectra, so the cut
binds almost everywhere at either depth, and ties are 0.1 % of the discards at both. A rule that keeps
the ties cannot replace the flag at the depth the proposal uses either, which is why the fair vote,
not a tie rule, is the thing being measured against it.

### Measured: the N multiplier lands in the retained PSM pool, not in the spectra

Every arm's `/usr/bin/time -v` peak resident size, read together, says where slicing spends memory.
The sweep arms are at depth 100:

| Set | 1 slice | 4 slices | 8 slices | 16 slices |
|---|---|---|---|---|
| D8a | 51 GB | 177 | 282 | 399 (hit the 400 GB cap) |
| D1 | 66 | 150 | 244 | 399 (capped) |
| CI-diapasef | 88 | 151 | 246 | 399 (capped) |
| D6 | 17 | 28 | 45 | 61 |

Three comparisons locate the growth, and two of them rule a candidate out.

1. **Not the spectra.** Slicing splits one window's scans into N spectra, so it partitions the same
   peaks rather than copying them. The peak data cannot grow with N, and the table above grows by
   five times on D8a.
2. **Not the PIN rows.** `--dia-keep-per-peptide` makes the PIN 1.8 to 9.7 times longer, and
   `pkeep-ms8-q1-k300` and `retr-ms8-k300` both peak at **177 GB** on D8a and both at 72 GB on D6.
   PIN rows are streamed to disk, so they are not what is held.
3. **The retained pool.** Raising the depth three times at a fixed slicing moves memory the same way
   as raising the slices: D8a at eight slices goes 96 GB at depth 100 to 177 GB at depth 300, and D6
   goes 44 to 72. The depth sets `retained_top_n`, which is the rows each spectrum keeps while it is
   scored, so slices and depth multiply the same term.

So the cost is the per-spectrum candidate pool, held for many spectra at once, and N and the depth
both multiply it. Fitting the table gives a slice-independent base of about 14 GB on D6, 18 on D8a
and 65 on CI-diapasef, plus roughly 3 GB a slice on D6 and 23 to 33 on the dense sets. That is why
sixteen slices fits on the lightest set and hits the cap on the other three.

The fix this points at is to bound how many spectra hold a live pool at once rather than to shrink
the pool, since the pool is the thing the depth and the slicing are both buying. Nothing here needs
a new parameter: the bound is the memory the user already states through `--rescore-memory-gb`.

Today's code has already moved the wall. CI-diapasef at four slices and depth 300 peaks at 118.8 GB
where the old sweep measured 151 GB at four slices and depth 100, which is 21 % less memory for three
times the depth. If that ratio holds at eight slices, the old 246 GB becomes about 195 GB and the arm
fits, which is what jobs 62999433 and 62999438 are measuring.

## Measured: a global slice count is wrong inside one run, not only between runs

The span report was one median a set, which only shows that one count cannot serve four methods.
It does not say whether a width changes anything inside a single run. Job 63026851 reads the same
`DiaFrameMsMsWindows` table the reader slices on and reports the span of every window of a run:

| set | windows | min | median | max | max/min | N at width 0.05, narrowest | widest |
|---|---|---|---|---|---|---|---|
| D8a | 24 | 0.1875 | 0.3071 | 0.5840 | **3.11** | 6 | 22 |
| D6 | 33 | 0.1193 | 0.1261 | 0.1313 | 1.10 | 4 | 4 |
| D1 | 32 | 0.1992 | 0.3741 | 0.5490 | **2.76** | 7 | 21 |
| CI-diapasef | 32 | 0.1992 | 0.3741 | 0.5490 | **2.76** | 7 | 21 |

Three of the four sets give their own windows a threefold range of mobility span, and every window
of every run has its own scan range (`distinct` equals `windows` in all seven runs read). So one
count gives one search a threefold range of slice widths: on CI-diapasef at four slices the narrowest
window gets slices of 0.0797 1/K0 and the widest gets 0.2196.

That is a stronger reason for a width than the one this work started from. A count cannot be right
for two windows of the same run at once, so no single count, tuned however carefully, can give the
whole run the slice width that works. D6, the one set whose windows are near-uniform, is also the
set where four slices already helped most, which fits: four slices give its windows 0.0504 and
nothing is left behind.

## A prediction written before the eight-slice arm lands

The four sets' window mobility spans differ threefold (D6 0.1261, D8a 0.3071, D1 and CI-diapasef
0.3741 1/K0), so one slice count gives each set a different slice width. A slice spans two N+1ths of
its window, so at N = 4 the slice width is 0.0504 on D6, 0.1228 on D8a and 0.1496 on CI-diapasef.
The gains at N = 4 follow the same order as the slice width, not the slice count: D6, with the
narrowest slices, gains 10.5 %, while CI-diapasef, with slices three times wider, is still climbing
at eight.

That suggests the controlling quantity is the slice width in 1/K0 and not the count. The prediction,
written while jobs 62999433 and 62999438 are still running:

1. CI-diapasef at eight slices (slice width 0.0831) should gain clearly over four (0.1496), because
   its slices are still wider than D6's at four.
2. The gain should start to flatten near a slice width of about 0.05, which is where D6 already sits.
3. A set given slices much narrower than a precursor's own 1/K0 peak should lose, because the
   precursor's signal is then split across slices.

The third point needs the peak width itself, which job 63021407 measures. If point 1 fails and eight
slices plateaus, then the controlling width is nearer 0.10 and D6 at four slices is already
over-sliced, which would refute the ordering above.

## Measured: the width arm on CI-diapasef is exactly equal-cost, 128 slices against 128

One window becomes N slice spectra a frame, so the sum of N over a run's windows is what multiplies
the spectra total. Computed from `DiaFrameMsMsWindows` alone, before the arm finished (job 63037263):

| set | windows | sum N at 4 slices | at width 0.1496 | 0.0831 | 0.0500 | 0.0420 |
|---|---|---|---|---|---|---|
| CI-diapasef | 32 | 128 | **128** | 256 | 446 | 536 |
| D8a | 24 | 96 | 88 | 172 | 298 | 356 |
| D6 | 33 | 132 | 33 | 66 | 132 | 165 |

On CI-diapasef a width of 0.1496 asks for **exactly as many slice spectra as four slices a window**,
128 against 128, while giving each window between 2 and 6 by its own span. So job 63035535 is a
matched-cost comparison in the strictest sense: the same number of slices, placed differently. Any
difference it finds is from placement, not from buying more.

The last column is the cost of one ion a slice: 536 slices on CI-diapasef, 4.2 times the four-slice
arm. That is the price of the ion-width rule, and it is why the rule needs the gain to be measured
before it is proposed as a default.

D6's row shows the other half of the picture. Its windows are narrow, so the width that suits
CI-diapasef gives D6 one slice a window and undoes the slicing that helps it most. A width is not a
number that can be shared across methods at a fixed value any more than a count is; what makes it the
right unit is that it has a physical meaning a method can be measured against, while a count does not.

## Measured, then refuted by the third set: the seven-ion-widths pattern does not hold

With two sets measured, the ion width looked like it scaled with the window span, and I wrote that up
as a correction to my own earlier argument. The third set arrived minutes later and refutes the new
claim:

| set | anchors | median spread (sd) | ion width (FWHM) | median window span | window in ion widths |
|---|---|---|---|---|---|
| D6 | 2,327 | 0.0072 | 0.017 | 0.1261 | 7.4 |
| D8a | 39,743 | 0.0180 | 0.042 | 0.3071 | 7.3 |
| D1 | 55,280 | 0.0045 | 0.011 | 0.3741 | **35.3** |

D6 and D8a agree at about seven and D1 is five times that, on the best-sampled measurement of the
three. So there is no constant number of ions a window, and the tidy story the first two sets told was
a coincidence of two points.

The reason is probably in what the measurement actually covers, and it limits how this figure can be
used. The spread runs over every MS1 peak inside the gate's ppm tolerance, so it mixes the width of
one ion with the separation of other species sharing that m/z. A set with crowded isolation windows
reads wider for that reason alone, not because its ions are wider. Comparing D8a's 0.042 with D1's
0.011 therefore compares interference as much as peak width, and only within one set is the figure a
clean floor for the slice width.

What survives, and it is the part the flag needs: within a run, an ion's width does not follow the
span of the window it happens to fall in, while a count makes every window the same. That argument
never depended on the cross-set ratio.

What does not survive is the prediction that followed from the ratio. Fourteen slices is what one ion
a slice asks for on D6 and D8a; on D1 and CI-diapasef the same rule asks for about seventy, which is
not a thing to run. The D8a dose-response at 4, 8 and 14 slices still tests whether the gain keeps
rising on the set the rule was derived from, and it is now a test of that set rather than of a law.

## Measured: the vote's length bias costs 3.7 % of the identifications on D8a

The depth flag works because the vote cut ranks by the raw count of matched ions, which a short
peptide cannot win: it has fewer ions to match. `--dia-vote-length-norm` divides the existing rank key
by two ion series over the candidate's own residue gaps, so the divisor is the candidate's own length
and the RT term keeps its weight. No constant.

D8a, eight slices, default depth, one run, matched paired entrapment FDP (jobs 63018656 and
63018657):

| alpha | raw count, N | its FDP | matched share, N | its FDP | change |
|---|---|---|---|---|---|
| 0.001 | 60,227 | 0.00080 | 61,967 | 0.00092 | +2.9 % |
| **0.005** | **66,681** | **0.00439** | **69,152** | **0.00424** | **+3.7 %** |
| 0.01 | 69,648 | 0.00827 | 72,208 | 0.00900 | +3.7 % |

The 0.005 row is the one that settles it: the matched share finds 3.7 % more precursors at a *lower*
measured FDP, so the gain is not bought with false positives. At 0.01 the FDP is a little higher, so
that row is not a matched comparison and is shown only for completeness.

Cost: 2,738 s against 2,613 s of wall time (+4.8 %), 99.6 GB against 96.6 GB of peak resident size
(+3.1 %), the same 0.52 CPU efficiency. That is far below the depth flag's 1.5x wall and 1.8x memory.

### Refuted: the fair vote cannot replace the depth flag, and the two overlap

This was the test that mattered, and it says no. D8a, eight slices, one run, all four combinations on
one binary (jobs 63018656, 63018657, 63020150 and 63018658):

| arm | wall | peak RSS | alpha 0.005: N (FDP) | alpha 0.01: N (FDP) |
|---|---|---|---|---|
| raw count, default depth | 2,613 s | 96.6 GB | 66,681 (0.00439) | 69,648 (0.00827) |
| matched share, default depth | 2,738 s | 99.6 GB | 69,152 (0.00424) | 72,208 (0.00900) |
| raw count, depth 300 | 3,928 s | 177.3 GB | **73,921** (0.00514) | 77,075 (0.00942) |
| matched share, depth 300 | 4,010 s | 176.5 GB | **74,762** (0.00476) | 78,242 (0.00991) |

The depth flag is worth +10.9 % at alpha 0.005 and the fair vote +3.7 %. The fair vote at the default
depth reaches 69,152 where the depth flag alone reaches 73,921, so it recovers about a third of what
the deeper pool recovers. **My hypothesis, that fixing the ranking would make the depth flag
unnecessary, is refuted.** The flag keeps its reason to exist.

The two also overlap rather than add. On top of depth 300 the fair vote is worth +1.1 %, against
+3.7 % at the default depth. That is what should be expected once stated plainly: a deeper pool
already reaches many of the short peptides the unfair ranking pushed below the cut, so fixing the
ranking has less left to find. Both changes attack the same loss from different ends.

What the table does say for the fair vote is that it is cheap. The depth flag costs +50 % wall time
and +84 % memory for its +10.9 %; the fair vote costs 5 to 13 % wall and 3 to 5 % memory across the
arms measured for its +3.7 %, and adds +1.1 % even where the depth flag is already in force, at a
lower measured FDP (0.00476 against 0.00514). It is a better ratio, not a replacement. The +4.8 % and
+3.1 % quoted here earlier came from seed 42 alone; seed 7 cost +13.3 % wall on the same comparison.

#### Measured, not asserted: both changes gain short peptides, and two thirds are the same ones

The overlap above was explained with a story, that a deeper pool already reaches the short peptides
the raw count pushed below the cut. Job 63047495 reads the four arms' own identifications at
q <= 0.01 and checks it:

| arm | peptides | median length | mean |
|---|---|---|---|
| raw, default depth | 57,756 | 15.0 | 15.26 |
| share, default depth | 60,272 | 14.0 | 15.07 |
| raw, depth 300 | 64,343 | 14.0 | 15.05 |
| share, depth 300 | 66,604 | 14.0 | 14.88 |

| change | peptides gained | median length of the gain | baseline median |
|---|---|---|---|
| share, default depth | 5,607 | **12.0** | 15.0 |
| raw, depth 300 | 8,301 | **12.0** | 15.0 |
| share, depth 300 | 10,958 | **12.0** | 15.0 |

Both changes gain peptides with a median length of 12 against a baseline median of 15, so the length
bias is where both of them act. And **3,786 of the fair vote's 5,607 gained peptides, 67.5 %, are also
gained by depth 300**, which is the overlap in peptides rather than in counts. The 1,821 it finds that
the deeper pool does not are what the +1.1 % on top of depth 300 is made of.

The arithmetic also closes: 8,301 plus 5,607 less the 3,786 shared is 10,122, against the 10,958 the
two together actually gain, so about 800 peptides need both changes at once.

#### The peptide keep is not a length fix, and that is why it stacks

The same question asked of all three changes on D8a at eight slices, against the raw count at the
default depth as the shared baseline (job 63054347, baseline median length 15.0):

| arm | peptides | median length | gained over base | median length of the gain |
|---|---|---|---|---|
| raw count, default depth | 57,756 | 15.0 | 0 | - |
| peptide keep, default depth | 58,439 | 15.0 | 2,968 | **14.0** |
| fair vote, default depth | 60,272 | 14.0 | 5,607 | **12.0** |
| raw count, depth 300 | 63,886 | 14.0 | 8,312 | **12.0** |
| keep and depth 300 | 65,183 | 14.0 | 9,376 | 13.0 |

The keep's gain has a median length of 14 against the baseline's 15, while the depth flag and the fair
vote both gain at 12. So the keep is **not** acting on the length bias: it recovers a different
population, which is what its mechanism says it should, since it keeps a peptidoform's best row
against a per-scan cut rather than re-ranking candidates by their evidence.

The overlaps say the same thing:

| gain of | peptides | also found by | shared |
|---|---|---|---|
| depth 300 | 8,312 | the keep alone | **21.5 %** |
| depth 300 | 8,312 | the fair vote | 43.4 % |
| the keep alone | 2,968 | depth 300 | 60.3 % |
| the fair vote | 5,607 | depth 300 | 64.3 % |
| the fair vote | 5,607 | the keep alone | **20.2 %** |

Two changes that act on the same bias share most of their gain: the fair vote and the depth flag share
64.3 % in this direction. The keep shares only about a fifth with either of them. So the keep stacks
with both, while the fair vote and the depth flag mostly do not stack with each other. A combined
proposal should expect keep plus depth to approach the sum of their parts, and should not expect that
of the fair vote on top of a raised depth.

One caveat on these comparisons: the keep and depth arms were built from different commits than the
fair-vote arms. The data, the FASTA and the seed are the same, so a peptide is the same peptide, but
these are not four arms of one binary the way the four in the table above are.

### D6 replicates the direction, with one run of four against it

D6, four runs, eight slices, default depth, the same pair of arms (jobs 63018659 and 63018660):

| run | alpha 0.005: raw N (FDP) | share N (FDP) | alpha 0.01: raw N (FDP) | share N (FDP) |
|---|---|---|---|---|
| 1 | 15,652 (0.00677) | 16,389 (0.00610) | 19,142 (0.01045) | 19,565 (0.01032) |
| 2 | 20,742 (0.00434) | 21,890 (0.00489) | 22,599 (0.01040) | 23,601 (0.01017) |
| 3 | 16,241 (0.00474) | **15,095 (0.00351)** | 19,460 (0.00935) | **19,340 (0.00786)** |
| 4 | 15,219 (0.00637) | 16,409 (0.00542) | 19,022 (0.01130) | 20,045 (0.01257) |
| sum | 67,854 | 69,783 (**+2.8 %**) | 80,223 | 82,551 (**+2.9 %**) |

The direction holds at +2.8 to +2.9 % over the four runs, smaller than D8a's +3.7 %, and the mean
measured FDP is a little lower with the fair vote at both alphas.

Run 3 goes the other way at both alphas, and its FDP falls furthest at the same time (0.00474 to
0.00351, and 0.00935 to 0.00786). That is the confound this comparison always carries: the arms are
lined up at the same nominal alpha and not at the same measured FDP, so a change that shifts a run's
score distribution can trade identifications for a stricter real threshold. Run 3 looks like that
rather than a loss of signal, but it is not proof, and a run that moves backwards belongs in the table
rather than inside an average.

Cost on D6: 3,145 s against 2,943 s wall (+6.9 %), 54.1 GB against 50.9 GB (+6.3 %).

The two arms share one binary, so the contrast holds, but that binary came from the slot built before
the rustfmt sweep was undone. Jobs 63034429 and 63034430 repeat the pair on the clean slot `vln2` at
`1800fdd9`, and the number above will be replaced by the clean one.

What this does not yet answer is whether the fair vote can **replace** the depth flag rather than add
to it. The arms at depth 300 (63018658 and 63020150) are the test: if the matched share at the default
depth reaches what the raw count reaches at 300, the depth flag has no reason to exist.

## Measured: a precursor's own 1/K0 peak width, the denominator a derived width needs

The MS1 gate's learned margin could not serve as this denominator, because it is an anchor's
distance from its own mobility slice and so a function of the slicing in force. `dia_ms1_mobility_width`
measures something that is not: the intensity-weighted 1/K0 spread of a confident precursor's own MS1
peaks within the gate's ppm tolerance, taken over the gate scans rather than a slice. On D8a, from
39,743 calibration anchors (job 63030077, slot `vln2` at `1800fdd9`):

| quantile | 10th | 25th | median | 75th | 90th |
|---|---|---|---|---|---|
| spread, sd of 1/K0 | 0.0010 | 0.0044 | **0.0180** | 0.0498 | 0.1000 |

A Gaussian of sd 0.0180 has a full width at half maximum of 0.042 1/K0, so at the median an ion
occupies about 0.04 1/K0 of the mobility axis.

The upper tail is not trustworthy as a single ion's width, and the reason is in the method: the
spread is taken over every MS1 peak inside the ppm tolerance, so a second species co-isolated at the
same m/z and a different mobility widens the figure. The 90th percentile of 0.1000 is more likely two
ions than one wide one. The median and the lower quartile are the parts that describe one ion.

Read against the slice widths already measured, this says where the useful range ends:

| arm | slice width | against a 0.042 ion |
|---|---|---|
| D6 at 4 slices | 0.0504 | about one ion wide |
| CI-diapasef at 8 slices | 0.0831 | still two ions wide |
| CI-diapasef at 4 slices | 0.1496 | three to four ions wide |
| a width of 0.05 on CI-diapasef | 0.05 | about one ion wide, which needs 7 to 21 slices a window |

So CI-diapasef at eight slices is not yet at the point where slicing starts to cut ions in half,
which is what the arm now running will show, and D6 at four slices already is. That is the ordering
the prediction above sets out, and it now has its denominator from the data rather than from a
chosen number.

## A number not to quote: PSMs at nominal q rise with the slice count by construction

While the eight-slice arms ran, the first three finished runs reported 791,585, 954,263 and 941,155
PSMs at nominal q <= 0.01 against 598,211, 596,410 and 609,691 for the same runs at four slices.
That is +32 % to +60 % and it is **not** a gain. A slice is searched as its own spectrum, so one
precursor can win a PSM in several overlapping slices of the same window, and the PSM count rises
with the slice count whether or not any new peptide is found. The graded number comes after
`andes quant finalize`, which works at the precursor level across runs, and is read at matched
paired entrapment FDP. The nominal count is recorded here only so it is not mistaken for a result
later.

## A mistake worth recording: I ran the sweep I criticised

The depth pull-request draft criticises the earlier `428aae69` for mixing a one-line pool fix with a
workspace-wide `rustfmt` sweep of 209 files. Building the matched-share vote cut, I ran
`cargo fmt -p search -p andes -p output`, which formats whole crates rather than the files I had
touched, and committed **159 files, +3908/-1309** for a change that is 10 files and +52/-3. The slot
build caught it the way CI would: `no_new_source_file_over_the_budget` failed, because reformatting
pushed a file past 1,500 lines.

The branch was rebuilt by resetting to its base and re-applying each change with an exact edit, which
is what the instruction "format only the files you change" asks for. `exp/dia-vote-length-norm-clean`
is the result: `cb4639e1` for the switch and `1800fdd9` for the width diagnostic, 12 files in total.
The arms already running (63018656 to 63018660, 63020150) use the slot built from the formatted
branch, so their binary carries the sweep. The comparison inside each pair is still sound, since the
control and the switch share one binary, but any arm that supports a proposal will be rerun on the
clean slot `vln2`.

## Scripts

`eval/d8a_intensity.py`, `eval/d8a_focus.py`, `eval/d8a_focus_read.py`, `eval/d8a_scan_rank.py`,
`eval/d8a_win.py` (the window and slice mobility spans, job 62142861), `eval/d8a_im_err.py` (how
far a confident identification is from its predicted 1/K0, job 62304607) and
`eval/pkeep_quant_shared.py` (the cell-matched ratio accuracy of two arms, jobs 62408519 and
62409224), `eval/pkeep_pg_shift.py` (which protein groups the keep rule gains and loses, job
62413033) and `eval/d8a_scan_split.py` (what beats a dropped precursor at its own scan, jobs
62490838, 62491105 and 62491475, which stops at its own validity check) under
`/nfs/research/juan/singj/pr654`, with copies in
`docs/benchmarks/results/pr654/scripts/`. They key peptides the same way as the other `d8a_*`
scripts and fail loudly when the keys do not match DIA-NN.

## The shared fileset filled, and five arms died on it

At about 19:00 on 29 Dec the GPFS fileset behind `/nfs/research/juan/singj` reached 100 % with
277 GB free of 200 TB, and every search still running failed with `Disk quota exceeded (os error
122)`. The arms lost are:

| job | arm | what it was for |
|---|---|---|
| 62999433 | `retr-ms8-k300` on CI-diapasef | eight slices with depth 300, 5 of 6 runs done |
| 62999438 | `pkeep-ms8-q1-k300` on CI-diapasef | the same with the keep, 5 of 6 runs done |
| 63035535 | `retr-ms1-x1496-k300` on CI-diapasef | the equal-cost slice-width arm, 128 against 128 |
| 63038173 | one of the two Orbitrap controls | the fair vote off diaPASEF |
| 63089068 | `kod2-ms8-q1` on D6 | the clean depth-by-keep pair from one binary |
| 63088094 | `vnorm2-ms4-v1` on D8a | the missing cell of the slice dose-response |

This is not an andes fault and not a fault in any arm's design. It is also not mine to clear alone:
this work holds 9.7 TB of the 200 TB, about 5 %, on a fileset shared across the group, so deleting
only my own outputs would not refill it. The one directory I did remove is `r96/vnorm2-ms4-v1`,
55 GB, the arm that had just died with no graded output of its own.

What this costs, stated plainly: the eight-slice CI-diapasef pair was four and a half hours in and is
the arm that would have told us whether the depth and keep gains survive at eight slices on the
weakest set. The slice-width arm was the fairer of the two tests of that flag, though the D8a arm and
the window-density measurement already answer it. The clean D6 keep pair is a half-hour arm and is
the cheapest to repeat.

No further arms will be submitted until there is room, because a submitted arm now burns 96 CPUs for
an hour and then fails in the same way. The three gradings that were chained behind these jobs will
report the arms as incomplete rather than grade a partial set, which is the behaviour the scripts
were given for exactly this case.

### What landed from the clean depth-by-keep pair before the quota hit

The no-keep half finished. `pkeep-ms8-q0` on D6, eight slices, default depth, from slot `kod2`
(`760c3fc6`, binary sha `7dbdac0e7e26b883...`), graded by job 63089150 (`r96/eval/kod2d6.json`):

| alpha | N a run | paired FDP |
|---|---|---|
| 0.001 | 10,394 | 0.00070 |
| 0.005 | 16,964 | 0.00556 |
| 0.01 | 20,056 | 0.01038 |

Wall 2,877 s, peak RSS 50.2 GB, CPU efficiency 0.40, four runs.

The keep half, `kod2-ms8-q1`, died on the quota, so the clean 2x2 is still open. One thing the half
that landed does say: this arm reports 20,056 at a nominal 1 % q where the Dec-25 `main-ms8` row used
in the 2x2 above sits at a measured 1.24 % FDP, so the two binaries do not line up at nominal q and
the caution on that row was the right call. Repeating `kod2-ms8-q1` is a half-hour arm and is the
cheapest of the lost work to recover.

The slot built for the width diagnostic's formatting fix is green and recorded: slot `k0w3`, commit
`cf17c59b`, binary sha `1c8b477877b929d6...`, job 63105420, build with 0 warnings, clippy clean with
the benchmark features and with the default ones, 382 `input` tests passed, `--dia-vote-length-norm`
present and hidden. The commit changes line wrapping inside one expression and nothing else.

### The arms are back, on a fileset that has room

The research fileset kept filling, 277 GB free at 19:00 and 70 GB at 19:14, so waiting for it was not
a plan. `/hps/nobackup/juan/pride` has 14 TB free, and it is writable from the compute nodes even
though the login node mounts it read-only, which a one-CPU test job established before anything was
resubmitted.

`bench96main.sbatch` and `grade96.sbatch` now take `R96_ROOT`, with the old path as the default, so
nothing already stored or already graded moves or re-resolves. An arm written elsewhere is graded by
passing the same root, and the arms it has to be compared against are symlinked into the new root,
which costs no space. The one trap, recorded because it cost two job submissions: symlinking the
arms that are *being recomputed* makes the runner's own "exists" guard refuse them, so those two
links had to come out again.

Resubmitted, with gradings chained by Slurm dependency:

| job | arm | cost |
|---|---|---|
| 63109246 | `kod2-ms8-q1` on D6, the missing cell of the clean depth-by-keep 2x2 | about 45 min |
| 63109247 | `vnorm2-ms4-v1` on D8a, the missing cell of the slice dose-response | about 25 min |
| 63109377, 63109379 | the eight-slice CI-diapasef pair, depth 300 with and without the keep | about 4.5 h each |

The CI-diapasef slice-width arm is **not** resubmitted. It was the confirmatory test of a flag that
the D8a arm and the window-density measurement have already answered against, so two hours of 96 CPUs
would buy a second opinion on a question that is closed. That is a decision, not an oversight.
