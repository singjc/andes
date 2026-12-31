# Pull request body: keep each peptidoform's best row through the DIA re-rank cut

This file is the text to paste. It holds no working notes and no correction history. The working
record, with every arm, job identifier and binary hash, is in `pkeep-pr-draft.md` and in the README of
this directory. Written in ASD-STE100: short sentences, active voice, one idea in each sentence.

Branch: `exp/dia-peptide-keep-main` (`59c26683`). It merges into `main` at `f196dc33` with no
conflicts.

**Status: draft. Every row of the main table has landed. Not opened: it waits for the maintainers'
approval, and for one check: the diaPASEF slice default moves to 20 (`pr-body-slices.md`), and this
change must not lose at 20 slices. Arms 63727189, 63727191 and 63727193 measure that. At 14 slices:
D6 +6.2 % at matched FDP, CI-diapasef +0.3 %, D1 a wash over two seeds (-1.3 % and +0.5 % at the
strict match). At 20 slices, D6 over two seeds: +1.9 % and +2.5 % at the alpha-0.01 match; at the
strict match the seeds disagree (about -8 % and +1.9 %). D1 at 20: +0.1 % at both matches, for +9 %
wall. CI-diapasef at 20 is pending.**

---

## What this changes

The DIA search cuts the candidate rows of each scan before the rescoring. The cut keeps the best rows
of each scan. If one peptidoform holds two of those rows, the cut can discard the best row of a
different peptidoform. That peptidoform then reaches the rescoring only through a scan off its elution
peak, where it had few competitors and matched few fragments.

After this change the cut also keeps the best row of every peptidoform. This is the new behaviour. It
adds no parameter and no constant. A PIN without a `Peptide` column keeps the per-scan cut alone, as
before.

## Measured effect against `main`

Each pair of arms uses the same machine, the same resources and the same parameters, and the default
retrieval depth that `main` uses. Every count is precursors for each run. A count is either at a
matched paired entrapment false discovery proportion, or at a fixed alpha with the measured proportion
beside it. The last column says which.

| Data | Instrument | Slices | `main` behaviour | This change | Change | Measure |
|---|---|---|---|---|---|---|
| D6, one binary | timsTOF Pro | 8 | 16,964 | 17,897 | +5.5 % | alpha 0.005, FDP 0.556 % to 0.517 % |
| D8a, two binaries | timsTOF diaPASEF | 8 | 67,579 | 69,352 | +2.6 % | matched FDP |
| CI-exploris, two binaries | Orbitrap Exploris | n/a | 48,578 | 51,992 | +7.0 % | matched FDP |
| CI-exploris, one binary | Orbitrap Exploris | n/a | 50,661 | 54,869 | +8.3 % | matched FDP 0.973 %; +7.1 % matched at 0.518 % |
| CI-astral, one binary | Orbitrap Astral | n/a | 197,054 | 197,879 | +0.4 % | matched FDP 0.477 %; at alpha 0.01, +0.4 % with FDP 0.921 % to 0.908 % |
| PXD002952, one binary | SCIEX TripleTOF 6600 | n/a | 47,996 | 49,293 | +2.7 % | matched FDP 0.931 %; +2.5 % matched at 0.435 % |
| D1, one binary | timsTOF Pro | 8 | 67,331 | 67,628 | +0.4 % | alpha 0.005, FDP 0.484 % to 0.471 %; +0.6 % matched |
| CI-diapasef, one binary | timsTOF diaPASEF | 8 | 63,490 | 63,898 | +0.6 % | matched FDP 0.449 %; at alpha 0.01, +0.9 % with FDP 0.913 % to 0.911 % |

"One binary" means both arms come from the same build and differ only in this behaviour. "Two
binaries" means the baseline comes from an older `main` build, so part of that difference can come from
the build.

## Measured effect on a deeper candidate pool

We also measured this change on a candidate pool three times deeper. That pool is not part of this
pull request. The rows show that the gain holds when more candidates reach the cut. No count goes down.

| Data | Instrument | Change | Measure |
|---|---|---|---|
| CI-exploris, two seeds | Orbitrap Exploris | +13.7 % and +10.9 % | matched FDP |
| PXD002952, one binary | SCIEX TripleTOF 6600 | +6.5 % | alpha 0.005, FDP 0.517 % to 0.444 % |
| D6, two seeds | timsTOF Pro | +6.9 % and +8.7 % | matched FDP |
| CI-astral, two seeds | Orbitrap Astral | +1.8 % and +1.9 % | alpha, the second an upper bound |
| D1, two seeds | timsTOF Pro | +1.4 % and +1.2 % | matched FDP and alpha 0.005 |
| CI-diapasef, 8 slices, two seeds | timsTOF diaPASEF | +0.6 % and +0.5 % | alpha 0.005, FDP falls on both |
| D8a, 8 slices | timsTOF diaPASEF | +0.5 % | matched FDP |

On diaPASEF data the gain falls as the mobility slice count rises. On CI-diapasef it is +4.1 % at one
slice, +1.3 % at four and +0.6 % at eight. A thinner slice puts fewer candidates in front of the cut,
so the cut discards less and this change rescues less.

## The change reranks, it does not retrieve

For every sequence DIA-NN accepts we put andes in one of four exclusive states: accepted, scored near
the cut, scored far from it, or never scored. The states sum to 100 % by construction.

On the SCIEX set the never-scored share is 11.5 % before this change and **11.5 %** after it. The
accepted share rises 3.2 points and the far share falls 2.7 points. On a diaPASEF set at eight slices
the never-scored share is 1.6 % before and **1.6 %** after, while the accepted share rises 0.7 points
and the far share falls 1.0 point. The change takes its gain from rows that the search already scored
and ranked badly. It does not reach a precursor that the search never considered.

The change also does not lean on cross-run transfer. On three matched pairs of one diaPASEF run the
transferred share moved by -0.2, +0.4 and +0.2 points.

## Cost

| Quantity | Measurement at `main`'s depth |
|---|---|
| Total wall time | CI-exploris 135.8 min against 133.6, D1 149.2 against 137.9, CI-astral 220.5 against 206.5, PXD002952 288.7 against 281.5, CI-diapasef 343.0 against 314.1 (one binary each); D8a 46.7 min against 43.9 |
| Memory | CI-exploris 56.3 GB against 53.4, D1 106.6 against 105.8, CI-astral 123.5 against 117.9, PXD002952 67.9 against 64.0, CI-diapasef 116.1 against 110.2 (one binary each); D8a 96.6 GB on both |
| Output size | PIN 3.4 to 4.6 times longer; whole run directory 1.6 to 1.9 times larger (interim, see below) |

PIN rows and disk use for the same one-binary pairs, read while the cross-run step still ran, so the
directory sizes are lower bounds:

| Data | PIN rows, `main` behaviour | This change | PIN size | Run directory |
|---|---|---|---|---|
| PXD002952 | 4.2 million | 18.8 million | 3.6 GB to 15.9 GB | 29.8 GB to 58.0 GB |
| CI-exploris | 3.0 million | 13.6 million | 2.6 GB to 11.8 GB | 23.8 GB to 44.9 GB |
| CI-astral | 16.5 million | 56.4 million | 14.1 GB to 48.4 GB | 98.3 GB to 160.4 GB |

The change writes the best row of every peptidoform, so the PIN grows with the number of peptidoforms
that have a row. This is the largest practical cost of the change. On PXD002952 the PIN accounts for
almost all of it: of 28.1 GB more on disk, 24.6 GB is the PIN, which this benchmark writes twice (with
`--output-pin` and inside `--quant-dir`), and 3.4 GB is the Percolator PSM tables. The quantification
files do not grow. A search that does not need the PIN can set the existing `--keep-pin false`. On the
deeper pool the CI-astral run directory reached 375 GB against 237 GB.

## Why there is no parameter

The change gives more precursors on every data set and every instrument class that we measured. No
count goes down. A switch that is off by default gives no user the gain. A switch that is on by default
is a parameter that nobody needs to set. So the change is the behaviour.

## What this evidence cannot tell you

Most rows have one decoy seed at `main`'s depth. The second seeds were run on the deeper pool. Three
rows on the deeper pool are upper bounds, because the arm with the change sits at a higher entrapment
proportion than its baseline. The run directory sizes above are lower bounds read before the runs
ended.

## Credit

The entrapment method and the paired false discovery proportion follow the FDRBench approach. The
rescoring approach follows mProphet, PyProphet and OpenSWATH. The benchmark harness and the DIA
comparison follow OpenDIA.
