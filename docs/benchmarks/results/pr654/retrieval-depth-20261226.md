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
| D1 | DIA-NN 2.7.0 | n/a | 69,267 | 0.31 % | 79.2 | 44.9 |
| CI-exploris | main-ms1 | 100 | 48,578 | 1.02 % | 130.5 | 54.1 |
| CI-exploris | retr-ms1-k300 | 300 | 48,305 (-0.6 %) | 1.04 % | 196.5 | 80.3 |
| CI-exploris | DIA-NN 2.7.0 | n/a | 53,520 | 0.28 % | 19.3 | 26.5 |
| CI-astral | main-ms1 | 100 | 204,050 | 0.96 % | 197.3 | 118.0 |
| CI-astral | retr-ms1-k300 | 300 | 204,764 (+0.3 %) | 1.00 % | 249.3 | 128.3 |
| CI-astral | DIA-NN 2.7.0 | n/a | 215,086 | 0.24 % | 39.1 | 43.0 |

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

## The mechanism, confirmed on the same keys

Repeating the overlap diagnostic on `retr-ms8-k300` against the same DIA-NN report, keyed on
(stripped sequence, charge):

| | main-ms8 (depth 100) | retr-ms8-k300 (depth 300) |
|---|---|---|
| andes precursors scored at any q | 3,853,934 | 4,993,463 |
| DIA-NN precursors andes never scores | 27,466 | **20,824** |
| shared at 1 % q | 46,657 | 50,779 |
| andes precursors at 1 % q | 70,955 | 76,944 |

So the depth did what it was predicted to do rather than something else: it pulled 6,642 DIA-NN
precursors out of the never-scored set, and 4,122 of them all the way to the 1 % cut. The 20,824
that are still invisible say depth 300 does not finish the job, which is consistent with depth 1000
still gaining at one slice.

## Orbitrap: flat on both classes, and therefore pure cost

| Set | Instrument | Depth 100 | Depth 300 | Change | Extra wall time |
|---|---|---|---|---|---|
| CI-exploris | Orbitrap Exploris, 6 runs | 48,578 | 48,305 | -0.6 % | +50 % |
| CI-astral | Orbitrap Astral, 6 runs | 204,050 | 204,764 | +0.3 % | +26 % |

Both are inside noise. That is the crowding explanation holding on the other instrument class: an
Orbitrap DIA window is not crowded enough for the depth cap to bind, so raising it buys nothing and
costs time. Note that CI-astral already identifies 204,050 precursors per run at depth 100, so this
is not a case of andes being starved of candidates in general.

This settles the shape of any default. A global depth of 300 would pay on every diaPASEF set and tax
every Orbitrap run. The depth has to follow the spectrum.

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

## Still open

Commit `95d9c5e3` on the same branch adds `--fragment-index-vote-ratio`, which makes the depth
follow the spectrum instead of the build: retrieval returns every candidate whose matched-ion count
is at least that share of the spectrum's best, floored at the configured depth and capped at eight
times it. Built as slot `retr2` (binary `fee786b5a52948d1...`, lint and tests clean) and measured at
ratio 0.50 on D8a at one slice, D6 at eight slices and CI-exploris (jobs 61790337, 61790338,
61790339). The question it has to answer is whether one rule gets the diaPASEF gain and the Orbitrap
cost at the same time. The reason to prefer it is in the tables above: the right depth is 300 or more
where a window is crowded and 100 where it is not, and a build-time constant cannot know which it is
looking at.

## Jobs

Builds 61679627 (slot `retr`, commit `06bf126f`) and 61788542 (slot `retr2`, commit `95d9c5e3`).
Benchmark 61680430 to 61680433, 61690615 to 61690618, 61733969, 61733971, 61790337 to 61790339.
Grading 61688113, 61689080, 61689713, 61742976, 61778200, 61787223, 61798577, into
`r96/eval/retr/`.
