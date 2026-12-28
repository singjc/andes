# PR draft: let a DIA run ask the fragment index for more candidates

Branch `fix/dia-retrieval-depth-clean` (`a22b95e4`, singjc/andes), four commits on `main`.
Not yet opened. This file holds the body text and the evidence behind each claim.

---

## Title

dia: let a run set the retrieval depth of the fragment index

## What this changes

andes retrieves DIA candidates from a fragment-ion index. The index returns a fixed 100 candidates
for each spectrum, ranked by matched b and y ions, with 3 matched ions at least. A candidate that
the index does not return is never scored, so it cannot appear in the output at any q value.

This change adds two hidden, experimental flags:

| Flag | What it sets |
|---|---|
| `--fragment-index-top-k N` | the candidates the index returns for each spectrum |
| `--fragment-index-vote-ratio F` | a depth that follows how crowded the spectrum is |

In DIA the depth also sets the re-rank pool, so the extra candidates stay in the pool instead of a
trim straight back to 100. Neither flag has a default. With no flag, andes behaves as before.

## Why

On one 400 ng HeLa diaPASEF run, half of the precursors that DIA-NN reports never get a row in
andes at any q value. The never-scored set holds more than twice the share of peptides of 9
residues or fewer. A short peptide has few fragments, so it loses a contest that matched-fragment
count decides, and a crowded window has many competitors for the same 100 places. A wider MS1 gate
made the result worse, because more noise then competed for the same 100 places. Both directions
point at the depth.

## Measured effect

PR 654 benchmark. 96 threads, 400 GB, AMD EPYC 9555, one identical search space for every arm.
Counts are precursors for each run at the largest q cut whose paired entrapment FDP (FDRBench) is
1 % at most, never at a nominal 1 % q.

| Set | Slices | Depth 100 | Depth 300 | Change | FDP before / after |
|---|---|---|---|---|---|
| D8a, 400 ng HeLa | 8 | 67,579 | **75,947** | +12.4 % | 1.03 % / 0.92 % |
| D8a | 1 | 36,547 | **46,425** | +27.0 % | 0.95 % / 0.95 % |
| D6, 0.75 to 15 ng | 8 | 18,676 | **20,628** | +10.5 % | 1.24 % / 1.01 % |
| D1, timsTOF Pro | 1 | 30,871 | **35,580** | +15.3 % | 1.00 % / 1.11 % |
| CI-diapasef | 1 | 31,322 | **33,663** | +7.5 % | 1.10 % / 1.10 % |

On the two diaPASEF sets the depth raises the count and lowers the measured FDP at the same time.
Two row-level comparisons of the stored outputs say what the depth does. First, for a row that both
arms hold, the score does not move: 98.6 to 99.5 % of shared rows are bit-identical and the mean
shift is 0.002 against a spread of 5.5 to 6.5. Second, the two arms write the same number of rows,
within 0.1 to 0.3 %, because the per-scan cut and not the pool decides how many rows a spectrum
keeps. So the depth substitutes rows rather than adds them.

The substitution is worth it. Of the precursors the deeper arm accepts and the shallower one does
not, the share that had no target row at all in the shallower PIN is 90.5 % on D1, 74.6 % on D6 and
53.1 % on D8a. The depth reaches evidence that no q value could have recovered.

The depth is for diaPASEF. On the three non-diaPASEF sets it does nothing or costs a little:
CI-exploris -0.6 %, CI-astral +0.3 %, D6 at one slice -1.8 %. That is why the flag has no default.

## Cost

| Set | Arm | Wall (min) | Peak RSS (GB) |
|---|---|---|---|
| D8a | depth 100, 8 slices | 43.9 | 96.6 |
| D8a | depth 300, 8 slices | 67.7 | 177.7 |
| D6 | depth 100, 8 slices | 44.0 | 44.9 |
| D6 | depth 300, 8 slices | 66.6 | 67.6 |

Depth 300 costs about 1.5 times the wall time and, at eight slices on a 400 ng run, about 1.8 times
the memory. The memory follows the pool, so the cost is the price of the extra candidates.

## The flags have no default on purpose

The right depth depends on the sample load and on the instrument, which is a property of the user's
run and of the user's budget, not a fact about the data that andes can read. A fixed 300 would be a
number fitted on this harness. The vote-ratio flag stays a diagnostic: the gains and the costs here
point at a per-spectrum pool as the better shape of this fix, and that shape does not exist yet, so
the ratio is not ready to be anyone's default.

## State of the evidence

Measured on diaPASEF sets D8a, D6, D1 and CI-diapasef, and on CI-exploris and CI-astral as
controls, at one decoy seed for most arms. A default change needs multi-seed, cross-species and
entrapment validation first, which is why these flags are hidden and off.

## Verification of this branch

The benchmark numbers come from commit `06bf126f`. This branch holds the same behaviour in a clean
history: the earlier `428aae69` mixed a one-line pool fix with a workspace-wide `rustfmt` sweep of
209 files, and a later perf commit carried its own revert. Here the pool fix is 2 files and +17/-5,
and the perf pair is gone.

Two checks say the cleanup kept the result:

- Build 62772968 (slot `rdc`, binary `a10a031b0f89d45c`): 0 warnings, clippy clean with and without
  the bench features, 360 + 1,297 tests passed.
- Job 62774589: one D6 run at depth 300 on this branch, against the stored run from `06bf126f`.
  Both PIN files hold 400,538 rows and have the same sha256 (`7d34074bb8b4501c`).
- Job 62779142: a row-level comparison of the depth-100 and depth-300 outputs on D6 and D8a, which
  is where the statement about substituted rows and unmoved scores comes from.
- Job 62785038: the accepted precursors of the two depths on D1, D6 and D8a, which is where the
  share of precursors absent from the shallower PIN comes from.

## Credit

OpenSWATH, mProphet and PyProphet for the peptide-centric DIA model, and OpenDIA for the benchmark
design that these arms follow.
