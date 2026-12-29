# diaPASEF re-measure of andes main, December 2026

Same datasets, resources and grading as the PR 654 three-tool benchmark: 96 CPU, 400 GB, AMD EPYC
9555, FDRBench protein-level entrapment, matched paired FDP. The question is what current `main`
changed on the four diaPASEF sets, where the December 9 measurement put andes at 30 % to 41 % of
DIA-NN.

## Binaries

| Arm | Commit | Notes |
|---|---|---|
| `andes`, `andes-ms8` | `43f29f52` (Dec 9) | the PR 654 measurement, kept for reference |
| `main-ms1`, `main-ms8` | `71c614be` (Dec 25) | `--predict rt,ms2` |
| `main-ms1-im`, `main-ms8-im` | `71c614be` | `--predict rt,ms2,im` |
| `diann` | DIA-NN 2.7.0 | `--reanalyse`, its own defaults |
| `opendia` | OpenDIA 0.1.0-alpha.3 | |

`-ms8` is `--dia-mobility-slices 8`. All andes arms run the same stage order as `bench96.sbatch`:
calibrate, search with `--dia --rescore`, interference removal, `quant finalize`.

## Precursors per run at matched paired FDP <= 1 %

| Dataset | Arm | Prec/run at paired FDP <= 1 % | PG/run | Wall (min) | Peak RSS (GB) | CPU eff |
|---|---|---|---|---|---|---|
| D6 | andes (Dec 9) | 9,641 | 2,468 | 18.1 | 18.8 | 38 % |
| D6 | main-ms1 | 11,271 | 2,504 | 26.3 | 17.1 | 31 % |
| D6 | main-ms1-im | 11,085 | 2,496 | 26.5 | 16.9 | 31 % |
| D6 | andes-ms8 (Dec 9) | 19,138 | 3,143 | 41.4 | 45.3 | 40 % |
| D6 | main-ms8 | 18,676 | 3,010 | 44.0 | 44.9 | 41 % |
| D6 | main-ms8-im | 18,668 | 3,090 | 43.9 | 45.0 | 40 % |
| D6 | **diann** | **23,895** | 3,022 | 20.3 | 24.7 | 49 % |
| D6 | opendia | 14,904 | 1,676 | 62.0 | 72.8 | 36 % |
| D8a | andes (Dec 9) | 33,978 | 6,024 | 23.6 | 68.3 | 42 % |
| D8a | main-ms1 | 36,547 | 6,059 | 34.0 | 51.1 | 34 % |
| D8a | main-ms1-im | 36,461 | 6,079 | 35.4 | 50.2 | 33 % |
| D8a | andes-ms8 (Dec 9) | 68,076 | 7,496 | 44.7 | 282.4 | 44 % |
| D8a | main-ms8 | 67,579 | 7,390 | 43.9 | 96.6 | 51 % |
| D8a | main-ms8-im | 67,755 | 7,398 | 44.2 | 96.7 | 51 % |
| D8a | **diann** | **112,128** | 8,340 | 21.5 | 48.7 | 82 % |
| D8a | opendia | 94,801 | 7,235 | 74.0 | 69.4 | 65 % |
| D1 | andes (Dec 9) | 28,330 | 6,602 | 84.2 | 69.0 | 47 % |
| D1 | main-ms1 | 30,871 | 7,248 | 146.2 | 66.6 | 36 % |
| D1 | main-ms1-im | 30,237 | 7,195 | 148.8 | 68.7 | 35 % |
| D1 | andes-ms8 (Dec 9) | 65,165 | 10,017 | 144.8 | 244.6 | 49 % |
| D1 | **diann** | **69,267** | 8,021 | 79.2 | 44.9 | 84 % |
| D1 | opendia | 51,115 | 5,665 | 129.0 | 385.0 | 45 % |

CI-diapasef is still running and will be added.

## What the numbers say

1. One mobility slice improved: D6 9,641 to 11,271 (+17 %), D8a 33,978 to 36,547 (+8 %). The arm
   still finds less than half of DIA-NN on both sets, so the gap is structural, not incremental.
2. Eight slices did not improve in identifications: D6 19,138 to 18,676, D8a 68,076 to 67,579, both
   about 1 % below December 9 and inside run-to-run noise.
3. Eight slices improved a lot in memory: D8a peak RSS fell from 282.4 GB to 96.6 GB, 2.9 times
   less, with the same identifications and the same wall time. The 400 GB ceiling that made the
   sweep impractical is no longer the blocker it was.
4. `--predict im` changes nothing measurable: D6 11,085 against 11,271, D8a 36,461 against 36,547,
   and the same at eight slices. The CCS prediction only feeds the two `p2_im_*` rescoring columns,
   so this is the expected size of effect, and it confirms that predicted 1/K0 is not where the
   diaPASEF gap lives.
5. Mobility slicing remains the only lever that moves diaPASEF: 1.66 times more precursors on D6 and
   1.85 times on D8a, at 2.6 times the memory and 1.3 to 1.7 times the wall time. Even so, eight
   slices reach 78 % of DIA-NN on D6 and 60 % on D8a.
6. One slice became slower: D1 84.2 to 146.2 min, D6 18.1 to 26.3, D8a 23.6 to 34.0, so 1.4 to 1.7
   times the wall time of December 9 for 8 to 17 % more precursors, at equal or less memory. CPU
   efficiency fell with it (D1 47 % to 36 %), so the added time is not all parallel work. Eight
   slices did not slow down, so the cost sits in a stage that one slice spends relatively more time
   in.
7. The D8a residual is not only mobility. D8a is a single run, and DIA-NN runs `--reanalyse`, which
   builds an empirical library from the run itself. andes has no equivalent second pass for a single
   run, so part of the 67.6k against 112.1k is the missing reanalysis, not the missing mobility.

## Correction to point 7, and the cause of point 6

DIA-NN's own D8a log says MBR was turned off ("at least two files are required"), so DIA-NN reached
112,128 on that run **without** a second pass. The missing reanalysis is not the explanation. The
measured cause is written up in `diapasef-nomination-gap-20261226.md`, and that page's own later
sections narrow what this line first claimed. The half that "never gets a row" came from a reader
fault; with the keying fixed the group andes never scores is 11,771 of DIA-NN's precursors, and at
`--fragment-index-top-k 300` it is 3,708. So D8a is mostly a **ranking** problem, not a nomination
hole, and the fixed 5 ppm `--dia-ms1-tol-ppm` gate against the run's measured 9.0 ppm MS1 error is a
suspect for the part that remains. The D8a study reads the rescored tables, so it is not touched by
the per-run PIN fault that invalidated the CI-diapasef nomination figures on 29 Dec.

The one-slice slowdown of point 6 is `quant extract`, not the search. On D1 the per-run search is
unchanged (600.9 to 556.1 s) while pass 2 in `quant extract` went from 155 s to 1,282 s per run.
The nominee count is identical (9,203,043), but `main` adds 4,312,179 charge siblings per run, which
raises the transferred rows from 3.36 M to 6.07 M and the sweeps per window from 10.6 to 14.5. The
time grew faster than the rows (8x for 1.8x the rows), so the per-window work is superlinear in the
rows placed in a window. Charge siblings are part of why `main` finds 8 to 17 % more precursors, so
this is a measured cost of a feature rather than a defect, but the superlinearity is worth fixing.

## Reading for the next step

Slicing buys identifications by cutting interference, and it pays for them with N times the spectra.
The per-peak mobility work (`docs/benchmarks/dia/pr654/diapasef_notes.md`) aims at the same
interference signal at one slice cost: keep each DIA window as one spectrum, but record where in
1/K0 each fragment peak sits, and let scoring ask whether a matched fragment sits at the precursor's
mobility. The measurement above sets the bar: on D6 it has to beat 11,271 and approach 18,676 to be
worth more than raising the slice count, and the slice count itself is now cheaper in memory than it
was in December.

## Jobs

Benchmark 61633851, 61633852, 61633968 to 61633973, 61634280 to 61634283. Grading 61637483 (D6,
first attempt 61636868 failed: the `techsdrf_env` conda environment was removed from codon, so
`grade96.sbatch` now uses the base anaconda python), 61637716 (D6), 61637717 (D8a). Results under
`/nfs/research/juan/singj/pr654/r96/`, graded JSON under `r96/eval/main/`.
