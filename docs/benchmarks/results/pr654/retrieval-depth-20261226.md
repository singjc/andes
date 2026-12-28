# diaPASEF: the fragment index returns too few candidates per spectrum

Date 2026-12-26. Branch `exp/dia-retrieval-depth` (singjc/andes), commit `06bf126f`, built as slot
`retr` (binary `e181055dd3e6580a...`). Baseline `main` at `71c614be`. PR 654 benchmark, 96 threads,
400 GB, AMD EPYC 9555, identical search space for every arm.

## The change

andes retrieves DIA candidates from a fragment-ion index that returns a fixed 100 candidates per
spectrum (`FRAGMENT_INDEX_TOP_K`), ranked by matched b/y ions, with at least 3 matched. A candidate
the index does not return is never scored and never appears in the output at any q.

`--fragment-index-top-k N` (hidden, experimental) sets that depth, and in DIA it also raises the
re-rank pool so the extra candidates are kept rather than trimmed straight back to 100. Nothing else
changed.

## Why it was tried

On D8a (one 400 ng HeLa diaPASEF run) half of the precursors DIA-NN reports never get a row in andes
at any q, and the never-scored set is enriched more than two to one in peptides of 9 residues or
fewer (`diapasef-nomination-gap-20261226.md`). A short peptide has few fragments, so it loses a
contest decided by matched-fragment count in a crowded window. Widening the MS1 gate made things
worse because it let more noise compete for the same 100 slots, which is the same conclusion from
the other direction.

## Result

Precursors per run at the largest q cut whose paired entrapment FDP (FDRBench) is at most 1 %.

| Set | Arm | Depth | Prec/run at matched FDP | Paired FDP at 1 % q | Wall (min) | Peak RSS (GB) |
|---|---|---|---|---|---|---|
| D8a | main-ms1 | 100 | 36,547 | 0.95 % | 34.0 | 51.1 |
| D8a | retr-ms1-k300 | 300 | **46,425 (+27.0 %)** | 0.95 % | 52.9 | 64.4 |
| D8a | retr-ms1-k1000 | 1000 | **50,984 (+39.5 %)** | 1.08 % | 65.8 | 102.1 |
| D8a | main-ms8 | 100 | 67,579 | 1.03 % | 43.9 | 96.6 |
| D8a | retr-ms8-k300 | 300 | **75,947 (+12.4 %)** | 0.92 % | 67.7 | 177.7 |
| D8a | DIA-NN 2.7.0 | n/a | 112,128 | 0.87 % | 21.5 | 48.7 |
| D6 | main-ms1 | 100 | 11,271 | 0.99 % | 26.3 | 17.1 |
| D6 | retr-ms1-k300 | 300 | 11,072 (-1.8 %) | 1.64 % | 47.9 | 30.1 |
| D6 | main-ms8 | 100 | 18,676 | 1.24 % | 44.0 | 44.9 |
| D6 | retr-ms8-k300 | 300 | **20,628 (+10.5 %)** | 1.01 % | 66.6 | 67.6 |
| D6 | DIA-NN 2.7.0 | n/a | 23,895 | 0.34 % | 20.3 | 24.7 |
| D1 | main-ms1 | 100 | 30,871 | 1.00 % | 146.2 | 66.6 |
| D1 | retr-ms1-k300 | 300 | **35,580 (+15.3 %)** | 1.11 % | 186.2 | 81.6 |
| D1 | retr-ms8-k300 | 300 | 72,932 (2.05x the one-slice arm) | 0.97 % | 198.8 | 166.1 |
| D1 | DIA-NN 2.7.0 | n/a | 69,267 | 0.31 % | 79.2 | 44.9 |
| CI-exploris | main-ms1 | 100 | 48,578 | 1.02 % | 130.5 | 54.1 |
| CI-exploris | retr-ms1-k300 | 300 | 48,305 (-0.6 %) | 1.04 % | 196.5 | 80.3 |
| CI-exploris | DIA-NN 2.7.0 | n/a | 53,520 | 0.28 % | 19.3 | 26.5 |
| CI-astral | main-ms1 | 100 | 204,050 | 0.96 % | 197.3 | 118.0 |
| CI-astral | retr-ms1-k300 | 300 | 204,764 (+0.3 %) | 1.00 % | 249.3 | 128.3 |
| CI-astral | DIA-NN 2.7.0 | n/a | 215,086 | 0.24 % | 39.1 | 43.0 |
| CI-diapasef | retr-ms1 | 100 | 31,322 | 1.10 % | 290.7 | 87.9 |
| CI-diapasef | retr-ms1-k300 | 300 | **33,663 (+7.5 %)** | 1.10 % | 398.3 | 112.9 |
| CI-diapasef | DIA-NN 2.7.0 | n/a | 93,235 | 0.45 % | 162.1 | 46.3 |

On D8a at one mobility slice, depth 300 buys 27 % more precursors at **exactly the same measured
FDP** (0.95 %), and depth 1000 buys 39.5 % at a slightly worse one (1.08 %). This is the first
change in this series that moves the diaPASEF gap. At one slice it recovers more than the mobility
work ever did, and it does so by scoring precursors that were previously invisible rather than by
rescoring the ones already there.

The depth and the mobility slices are additive, and the combination is the best diaPASEF result
andes has on either set. On both sets it raises the count **and** lowers the measured FDP:

| Set | main-ms8 (depth 100) | retr-ms8-k300 (depth 300) | Change | FDP before / after | Share of DIA-NN |
|---|---|---|---|---|---|
| D6 | 18,676 | 20,628 | +10.5 % | 1.24 % / 1.01 % | 78 % to 86 % |
| D8a | 67,579 | 75,947 | +12.4 % | 1.03 % / 0.92 % | 60 % to 68 % |

Depth at one slice is the opposite story on the two sets: +27 % on D8a, -1.8 % on D6. The slice
count explains it. At one slice a D6 window still holds every mobility, so the extra 200 candidates
are mostly interference and the q values drift (FDP 0.99 % to 1.64 %). At eight slices the windows
are clean, so the extra depth reaches real precursors instead. D8a is a 400 ng sample, so its
windows are crowded enough for depth to pay even at one slice. D1 (three timsTOF Pro runs) gains
15.3 % at one slice, so D6 is the exception and not the rule: D6 is the lowest-load set in the
benchmark, 0.75 to 15 ng.

On D6 the depth does not help at one slice. The raw count at a nominal 1 % q rises 11 % (11,271 to
12,546), but the measured FDP rises from 0.99 % to 1.64 %, so at a matched FDP the arm is flat. With
eight slices the same depth is clearly positive, as the table above shows.

CI-diapasef is the second diaPASEF dataset and it agrees. Six runs at one mobility slice, both arms
from the same binary (slot `retr`), both measuring the same 1.10 % paired FDP: depth 300 adds 7.5 %
precursors for 37 % more wall time and 28 % more memory. It is the weakest diaPASEF gain of the
three sets, which fits the reading above, because these runs are the least crowded diaPASEF windows
in the benchmark. andes is furthest behind DIA-NN here (33,663 against 93,235), and depth closes
none of that distance on its own.

## The mechanism, confirmed on the same keys

Repeating the overlap diagnostic on `retr-ms8-k300` against the same DIA-NN report, keyed on
(stripped sequence, charge). These counts are the corrected ones: the first version of this page
keyed andes's peptides with a regex that only removed bracket modification tags, and andes writes a
modification as `C+57.02146`, so every modified peptide (including every carbamidomethylated
cysteine, a fixed modification here) was wrongly counted as never scored. Re-run as jobs 61925439
to 61925441:

| | main-ms8 (depth 100) | retr-ms8-k300 (depth 300) |
|---|---|---|
| DIA-NN precursors andes never scores | 11,771 | **3,708** |
| DIA-NN precursors andes scores but does not identify | 31,733 | 34,684 |
| shared at 1 % q | 58,094 | 63,206 |

So the depth did what it was predicted to do rather than something else: it pulled 8,063 DIA-NN
precursors out of the never-scored set, and 5,112 of them all the way to the 1 % cut. What it leaves
behind is not invisibility but bad ranking: 34,684 of DIA-NN's precursors are in andes's table at
depth 300 and do not make the cut, against only 3,708 that never appear at all.

The short-peptide bias of the hole is strong and eases with depth. Among DIA-NN's D8a precursors,
peptides of nine residues or fewer are 58.5 % of the never-scored set at depth 100 against 13.7 % of
the shared set; at depth 300 the never-scored set is smaller but still shorter (59.0 % against
16.0 % shared). Short peptides have fewer matched ions, so they lose a fixed-depth vote to longer
competitors in the same window.

For the same reason the one-slice series quoted in an earlier version of this page (49,927 → 33,217
→ 21,755 never scored over depths 100, 300 and 1000) was also inflated by the keying bug and is
withdrawn. The eight-slice pair above replaces it.

## Orbitrap: flat on both classes, and therefore pure cost

| Set | Instrument | Depth 100 | Depth 300 | Change | Extra wall time |
|---|---|---|---|---|---|
| CI-exploris | Orbitrap Exploris, 6 runs | 48,578 | 48,305 | -0.6 % | +50 % |
| CI-astral | Orbitrap Astral, 6 runs | 204,050 | 204,764 | +0.3 % | +26 % |

Both are inside noise. That is the crowding explanation holding on the other instrument class: an
Orbitrap DIA window is not crowded enough for the depth cap to bind, so raising it buys nothing and
costs time. Note that CI-astral already identifies 204,050 precursors per run at depth 100, so this
is not a case of andes being starved of candidates in general.

This settles the shape of any default. A global depth of 300 would pay on all four diaPASEF sets
(D8a, D1, D6 at eight slices and CI-diapasef) and tax every Orbitrap run. The depth has to follow
the spectrum.

## Reading

The depth is a cap on how crowded a window andes can resolve, and it interacts with the mobility
slices because slicing is what makes a window less crowded. Raise the depth alone on a low-input
run and it buys interference. Raise it on a sliced window, or on a window that holds far more than
100 scoreable precursors, and it buys identifications that were previously invisible at any q.

A fixed number is therefore the wrong shape. The depth wants to follow how many candidates in a
window actually clear the minimum matched ions, which is a property of the window rather than of the
build. That is the next thing to build, and it has to be measured on low-input and high-load sets
and on Orbitrap, not only here.

Cost is real: at one slice depth 300 costs 56 % more wall time and 26 % more memory, depth 1000 costs
93 % more wall time and twice the memory. On eight slices depth 300 costs 51 % (D6) to 54 % (D8a)
more wall time and reaches 68 to 178 GB, so a 400 GB node still holds it but a smaller one would not.

## The adaptive rule, first attempt: a truncation bug, not a verdict

Commit `95d9c5e3` adds `--fragment-index-vote-ratio`, which makes the depth follow the spectrum
instead of the build: retrieval returns every candidate whose matched-ion count is at least that
share of the spectrum's best, floored at the configured depth and capped at eight times it. Built as
slot `retr2` and measured at ratio 0.50 against the fixed arms, at matched paired entrapment
FDP <= 1 %:

| Set | Depth 100 | Fixed 300 | Adaptive r50 | Wall 100 / 300 / r50 (min) |
|---|---|---|---|---|
| D8a, 1 slice | 36,547 | 46,425 | 44,426 | 34.0 / 52.9 / 42.0 |
| D6, 8 slices | 18,676 | 20,628 | 17,521 | 44.0 / 66.6 / 48.5 |

D8a keeps most of the gain for about half the extra time, but D6 loses 6.2 % against a baseline it
is supposed to floor at. The rule can only add candidates, so it should never score below depth 100.
That contradiction found a bug: `retained_top_n` in `search/resolve.rs` raised the per-spectrum PSM
pool for `--fragment-index-top-k` but not for the vote ratio, so the pool stayed at the DIA re-rank
pool of 100. A crowded window retrieved its deeper candidates and then dropped them before the MS2
re-rank could see them, while the extra candidates still displaced real ones inside the 100 slots.
That is a strict loss, and it matches what the two sets show: a crowded window partly works around
it, a sliced sparse window only pays.

Commit `428aae69` makes the pool follow the most the rule can return (the depth times
`CROWDED_DEPTH_CAP`), with a unit test that pins all four cases. Re-measured as slot `retr3`
(binary `e6375c288cb8d9ca`), both diaPASEF sets now put the adaptive rule at or above the fixed
depth:

| D8a, 1 slice | Prec/run at FDP <= 1 % | Measured FDP | Wall (min) | Peak RSS (GB) |
|---|---|---|---|---|
| depth 100 | 36,547 | 0.95 % | 34.0 | 51.1 |
| fixed 300 | 46,425 | 0.95 % | 52.9 | 64.4 |
| adaptive r50, truncated pool | 44,426 | 0.95 % | 42.0 | 55.7 |
| adaptive r50, pool fixed | **47,680** | 1.05 % | 59.6 | 85.6 |

| D6, 8 slices | Prec/run at FDP <= 1 % | Measured FDP | Wall (min) | Peak RSS (GB) |
|---|---|---|---|---|
| depth 100 | 18,676 | 1.24 % | 44.0 | 44.9 |
| fixed 300 | 20,628 | 1.01 % | 66.6 | 67.6 |
| adaptive r50, truncated pool | 17,521 | 1.08 % | 48.5 | 53.3 |
| adaptive r50, pool fixed | **20,749** | 1.08 % | 97.3 | 86.1 |

| D8a, 8 slices | Prec/run at FDP <= 1 % | Measured FDP | Wall (min) | Peak RSS (GB) |
|---|---|---|---|---|
| depth 100 | 67,579 | 1.03 % | 43.9 | 96.6 |
| fixed 300 | 75,947 | 0.92 % | 67.7 | 177.7 |
| adaptive r50, pool fixed | **77,970** | 0.94 % | 118.2 | 373.8 |

D8a gains 30.5 % over the baseline at one slice and 15.4 % at eight, D6 turns a 6.2 % loss into an
11.1 % gain, and all three sit 0.6 to 2.7 % above the fixed depth. The bug explains the whole earlier
contradiction.

The cost moved the other way, and this is now the problem with the rule. The pool has to hold up to
800 PSMs per spectrum whether or not the spectrum needed them, so it is dearer than retrieving a
fixed 300. D8a at one slice takes 59.6 min and 85.6 GB against 52.9 and 64.4; D6 takes 97.3 min and
86.1 GB against 66.6 and 67.6, which is 2.2 times the baseline wall time; D8a at eight slices takes
118.2 min and **373.8 GB**, against 67.7 and 177.7, which all but fills a 400 GB node. Paying twice
the memory for 2.7 % more precursors than a fixed 300 is not a good trade.

The reading is that the adaptive depth is right and the adaptive **pool** is not. The pool is sized
at the cap for every spectrum, while retrieval is sized per spectrum. Sizing the retained pool by
what retrieval actually returned for that spectrum should keep the yield and give back most of the
memory. That is the next change to make, not another sweep of the ratio.

Orbitrap says the same thing from the other side. CI-exploris with the adaptive rule gives 49,018
precursors per run at 1.03 % FDP against the baseline's 48,578 at 1.02 %, which is flat, and it pays
281.9 min and 107.0 GB for it against 130.5 min and 54.1 GB. Double the cost for nothing is exactly
what a pool sized at the cap does to a sparse window, so this number is a property of the pool, not
of the depth rule.

## The lazy pool: behaviour-neutral, and no help where the pool really fills

`TopNQueue::new` reserved its whole capacity for every spectrum, so a pool of 800 reserved 800 PSM
slots per spectrum whether or not the spectrum had that many candidates. Commit `35c30c81` reserves
only up to the DIA re-rank pool of 100 and grows past it on demand, which leaves every default search
byte-identical. Measured as slot `retr4` (binary `4b2675b0ed194f70`):

| D8a, 8 slices | Prec/run at FDP <= 1 % | Wall (min) | Peak RSS (GB) |
|---|---|---|---|
| adaptive r50, reserved pool (`retr3`) | 77,970 | 118.2 | 373.8 |
| adaptive r50, lazy pool (`retr4`) | 77,970 | 124.7 | 371.5 |

| CI-exploris, Orbitrap | Prec/run at FDP <= 1 % | Wall (min) | Peak RSS (GB) |
|---|---|---|---|
| adaptive r50, reserved pool (`retr3`) | 49,018 | 281.9 | 107.0 |
| adaptive r50, lazy pool (`retr4`) | 49,018 | 286.3 | 107.5 |

Identical precursors at an identical FDP on both sets, which is the proof that the change is
behaviour-neutral, and no memory back on either. So the 374 GB is not reservation slack: at a vote
ratio of 0.50 the pool fills with real retained PSMs even in an Orbitrap window. The hypothesis that
the memory was mostly unused reserved slots was wrong, the measurement says so plainly, and commit
`e1b5b661` reverts the change rather than keep code that buys nothing.

## Seed replicate: D8a holds, D6 does not

The same `retr` binary at decoy and finalize seed 7 instead of 42, depth 100 against depth 300
(jobs 61922141, 61922143, 61923507, 61923508):

| Set | Seed | Depth 100 at FDP <= 1 % | Depth 300 at FDP <= 1 % | Change | Baseline FDP |
|---|---|---|---|---|---|
| D8a, 1 slice | 42 | 36,547 | 46,425 | +27.0 % | 0.95 % |
| D8a, 1 slice | 7 | 37,576 | 45,464 | +21.0 % | 0.95 % |
| D6, 8 slices | 42 | 18,676 | 20,628 | +10.5 % | 1.24 % |
| D6, 8 slices | 7 | 20,154 | 20,103 | -0.3 % | 0.96 % |

D8a replicates: a fifth to a quarter more precursors either way. D6 does not, and the reason is in
the last column. At seed 42 the depth 100 baseline measured 1.24 % FDP, so the matched-FDP cut
pulled its count down to 18,676 from a raw 20,638; at seed 7 the same arm measured 0.96 % and kept
20,154. The raw per-run counts at a nominal 1 % q tell a steadier story on D6: 20,638 against 21,440
at seed 42 (+3.9 %) and 20,154 against 21,102 at seed 7 (+4.7 %).

So the honest reading is that depth 300 buys about 4 % on low-input D6, not 10.5 %, and most of the
headline D6 gain was the seed-42 baseline's own FDP overshoot. On D8a the gain is large and
replicates. One seed is not enough to call anything, which is exactly why this arm was run.

## Where this leaves the depth

Every arm, at matched paired entrapment FDP <= 1 %, against the same-commit depth 100 baseline:

| Set | Depth 100 | Fixed 300 | Adaptive r50 | Cost of the winner |
|---|---|---|---|---|
| D8a, 1 slice | 36,547 | 46,425 (+27.0 %) | 47,680 (+30.5 %) | 1.75x wall, 1.67x memory |
| D8a, 1 slice, seed 7 | 37,576 | 45,464 (+21.0 %) | not measured | 1.5x wall |
| D8a, 8 slices | 67,579 | 75,947 (+12.4 %) | 77,970 (+15.4 %) | 2.7x wall, 3.9x memory |
| D6, 8 slices | 18,676 | 20,628 (+10.5 %) | 20,749 (+11.1 %) | 2.2x wall, 1.9x memory |
| D6, 8 slices, seed 7 | 20,154 | 20,103 (-0.3 %) | not measured | 1.6x wall |
| D1, 1 slice | 30,871 | 35,580 (+15.3 %) | not measured | 1.5x wall |
| CI-exploris | 48,578 | 48,305 (-0.6 %) | 49,018 (+0.9 %) | 2.2x wall, 2.0x memory |
| CI-astral | 204,050 | 204,764 (+0.3 %) | not measured | 1.26x wall |

The recommendation that follows from this table:

1. **The fixed depth is the lever worth having, mostly on crowded diaPASEF.** D8a gains 21 to 27 %
   across two seeds at one slice and 12.4 % at eight, D1 15.3 %, and both Orbitrap classes are flat.
   On low-input D6 the gain is about 4 % at a nominal 1 % q and inside seed noise at matched FDP. It
   stays hidden and off by default until cross-species runs agree.
2. **The adaptive rule is not a default candidate as it stands.** It adds only 0.6 to 2.7 % over the
   fixed depth and costs 2x time and up to 374 GB, which is the whole node. Its depth rule is right;
   its pool is the wrong shape, and the lazy-reservation attempt at that showed the pool is full
   rather than slack.
3. **Depth does not close the diaPASEF gap by itself.** At eight slices andes reaches 77,970 against
   DIA-NN's 112,128, so 70 %. Only 3,708 of DIA-NN's precursors are then never scored at any q, so
   what is left is not a nomination hole: 34,684 are in andes's table and ranked too low to keep.
   The rest of this gap is a scoring and FDR question.

## The residual hole has no geometry

The 3,708 DIA-NN precursors that andes still never scores at depth 300 and eight slices were binned
over the three axes DIA-NN reports, in deciles of its own identified set (job 61925441):

| Axis | Never-scored share, lowest decile | Highest decile |
|---|---|---|
| Precursor m/z | 0.059 | 0.022 |
| Ion mobility 1/K0 | about 0.05 | about 0.02 |
| Retention time | about 0.05 | about 0.02 |

No axis has an edge. A misplaced isolation window, a mobility band that clips, or a gradient end
that the RT model mistimes would all show as one or two deciles far above the rest, and none does.
The gentle fall with m/z is the short-peptide bias again, since short peptides sit at low m/z. So
the residue of the nomination hole is not geometric, and it is small; the gap now lives in ranking.

## New rows or rescored rows? Measured row by row

The strong score builds three of its four null terms from the spectrum's candidate pool
(`fuse_strong_score`, `crates/scoring/src/psm/strong.rs`), so a deeper pool can in principle move
the score of a row that both arms already hold. Job 62779142 read the stored PINs of the depth-100
and depth-300 arms and matched every row on file, scan, label and peptide
(`scripts/depth_rescore.sbatch`, report in `r96/eval/depthrescore/`).

| Quantity | D6 (4 runs) | D8a (1 run) |
|---|---|---|
| rows at depth 100 | 2,012,868 | 11,071,660 |
| rows at depth 300 | 2,010,688 | 11,099,962 |
| rows both arms hold | 1,469,248 (73 %) | 6,426,693 (58 %) |
| rows only at depth 100 | 543,620 | 4,644,967 |
| rows only at depth 300 | 541,440 | 4,673,269 |
| shared rows whose score moved at all | 20,494 (1.4 %) | 34,348 (0.5 %) |
| median absolute score shift | 0.0000 | 0.0000 |
| 90th percentile absolute shift | 0.0000 | 0.0000 |
| mean score shift | +0.0020 | -0.0018 |
| score spread at depth 100 (stdev) | 5.5216 | 6.4773 |

Two things follow, and the second one corrects a guess that this page carried before.

**The score does not move.** For a row both arms hold, the deeper pool leaves the score alone: 98.6
to 99.5 % of shared rows are bit-identical, and the mean shift is 0.002 against a spread of 5.5 to
6.5. So the pool dependence of the strong score, which makes a focused search unsound as a
per-row score reference (a 27,650-peptide database is a different pool by orders of magnitude), does
not matter between a 100-row pool and a 300-row pool. The depth is safe to read as a retrieval
change and not as a scoring change.

**The depth does not lengthen the PIN. It substitutes rows.** Both arms write the same number of
rows, within 0.1 % on D6 and 0.3 % on D8a, because the per-scan cut and not the pool decides how
many rows each spectrum keeps. Depth 300 replaces about 540,000 D6 rows and 4.6 million D8a rows
with different ones. The identification gain is the composition of the rows that win the cut, not a
longer list. That also says where the keep rule fits: it is the one change in this series that adds
rows, because it ranks a second time by peptidoform instead of by spectrum.

### What the substituted rows are worth

Job 62785038 asked the same question of the accepted precursors: how many of the ones the deeper
arm gains had no target row at all in the shallower arm's PIN, so no q value there could have
reached them (`scripts/depth_yield.sbatch`, report in `r96/eval/depthyield/`).

| Quantity | D1 (1 slice) | D6 (8 slices) | D8a (8 slices) |
|---|---|---|---|
| accepted at depth 100 | 95,842 | 86,435 | 70,955 |
| accepted at depth 300 | 110,938 | 88,489 | 76,944 |
| gained at depth 300 | 32,461 | 9,799 | 11,384 |
| lost at depth 300 | 17,365 | 7,745 | 5,395 |
| **gained precursors absent from the depth-100 PIN** | **29,362 (90.5 %)** | **7,314 (74.6 %)** | **6,045 (53.1 %)** |
| gain at a matched FDP, for reference | +15.3 % | +10.5 % | +12.4 % |

So the substitution is worth it: between 53 and 91 % of what the deeper arm gains is a precursor the
shallower search never wrote a row for. The depth reaches evidence that no q value could have
recovered, on every set measured, D8a included. That is the difference between the depth and the
keep rule on D8a: the depth adds 6,045 unreachable precursors there and the keep rule adds 1,043.

## Still open

A cheaper way to spend the depth: the right pool is per spectrum, which is what the gains and the
costs above both point at. The pool is not the same thing as the per-scan cut, and the two behave
in opposite directions: a deeper pool with the cut left alone gains (this page), and a wider cut
with the pool left alone loses (`diapasef-contest-gap-20261227.md`). So "spend the depth where the
spectrum needs it" stays the open idea, and "write more rows for each spectrum" is closed.
Until a per-spectrum pool exists, a fixed 300 is the honest recommendation for diaPASEF
and the ratio flag stays a diagnostic. Any default change still needs multi-seed, cross-species and
entrapment validation.

## The branch that goes upstream

The commit history behind these numbers is not the history to propose. `428aae69` holds a one-line
pool fix and a workspace-wide `rustfmt` sweep in the same commit, 209 files and +4,142/-1,351,
against the rule in `CONTRIBUTING.md` that says to format only the files you change. It is also why
the stack conflicted in seven files nobody had touched.

Branch `fix/dia-retrieval-depth-clean` (`a22b95e4`) carries the same behaviour without the sweep.
The pool fix is 2 files and +17/-5: the pool follows the depth times `CROWDED_DEPTH_CAP`, and that
constant becomes `pub`. The perf commit `35c30c81` and its revert `e1b5b661` are both dropped,
since the pair nets to nothing.

Two checks say the cleanup kept the result. Build 62772968 (slot `rdc`, binary `a10a031b0f89d45c`)
reports 0 warnings, clean clippy with and without the bench features, and 360 + 1,297 tests passed.
Job 62774589 then reran one D6 file with `-k300` on that build and compared its PIN with the stored
`retr-ms8-k300` run from `06bf126f`: 400,538 rows each and the same sha256
(`7d34074bb8b4501c`), so the clean branch and the benchmarked commit agree row for row.

## Jobs

Builds 61679627 (slot `retr`, commit `06bf126f`), 61788542 (slot `retr2`, commit `95d9c5e3`),
61811295 (slot `retr3`, commit `428aae69`) and 61871450 (slot `retr4`, commit `35c30c81`, reverted
in `e1b5b661`), 62772968 (slot `rdc`, commit `a22b95e4`, the clean branch).
Benchmark 61680430 to 61680433, 61690615 to 61690618, 61733969, 61733971, 61790337 to 61790339,
61821959, 61821960 (failed on a missing argument), 61825394, 61825395, 61825744, 61847139, 61878335,
61878336.
Grading 61688113, 61689080, 61689713, 61742976, 61778200, 61787223, 61798577, 61806620, 61806621,
61844478, 61851472, 61868780, 61895809, 61908060, 61921220, 61921221, into `r96/eval/retr/`,
`r96/eval/r2/` and `r96/eval/r3/`. Diagnostics 61809523, 61810409, 61826529, 61829655, 61878889.
