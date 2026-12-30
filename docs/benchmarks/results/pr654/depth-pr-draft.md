# PR draft: let a DIA run ask the fragment index for more candidates

Branch `fix/dia-retrieval-depth-k` (`539b5e41`, singjc/andes), two commits on `main`, 4 files,
+18/-3. Not yet opened. This file holds the body text and the evidence behind each claim.

The earlier branch `fix/dia-retrieval-depth-clean` (`a22b95e4`) carried a second flag,
`--fragment-index-vote-ratio`, and that flag needed a new hard-coded constant,
`CROWDED_DEPTH_CAP = 8`, to bound what a crowded window could return. A new improvement earns a
parameter, never a constant, so the flag and the constant are both dropped. Nothing measured is
lost: the adaptive arm reached 47,680 on D8a against the fixed depth's 46,425, but at a measured FDP
of 1.05 % against 0.95 %, which is over the bound the other arms hold to, and it cost more time
(59.6 against 52.9 min) and more memory (85.6 against 64.4 GB). So the adaptive rule never beat the
fixed depth inside the rules of this benchmark. Its own commit also existed only to serve the ratio:
with the ratio gone, `retained_top_n` needs one `max` and no cap.

---

## Title

dia: let a run set the retrieval depth of the fragment index

## What this changes

andes retrieves DIA candidates from a fragment-ion index. The index returns a fixed 100 candidates
for each spectrum, ranked by matched b and y ions, with 3 matched ions at least. A candidate that
the index does not return is never scored, so it cannot appear in the output at any q value.

This change adds one hidden, experimental flag:

| Flag | What it sets |
|---|---|
| `--fragment-index-top-k N` | the candidates the index returns for each spectrum |

In DIA the depth also sets the re-rank pool, so the extra candidates stay in the pool instead of a
trim straight back to 100. The flag has no default. With no flag, andes behaves as before, and the
only new code on that path is one `max` in `retained_top_n`.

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

### The search phase alone, across every set with logs on disk

The table above is whole-pipeline wall time, which is what a user feels. The per-run **search phase**
costs more than that, because the cross-run phase after it does not change with the depth. Mean
per-run search time read from the stored logs, at no extra compute:

| set | depth 100 | depth 300 | change |
|---|---|---|---|
| CI-exploris | 174 s | 320 s | **+83.9 %** |
| CI-astral | 505 s | 829 s | **+64.2 %** |
| D1 | 915 s | 1,467 s | **+60.3 %** |
| CI-diapasef | 1,004 s | 1,524 s | **+51.8 %** |
| D6 | 95 s | 145 s | **+52.6 %** |
| D8a | 850 s | 1,260 s | **+48.2 %** |
| D6, eight slices | 164 s | 265 s | **+61.6 %** |
| D8a, eight slices | 1,761 s | 2,947 s | **+67.3 %** |

So the search phase costs **+48 to +84 %** while whole-pipeline wall costs about +50 %. Quote the
second to a user and the first to anyone profiling the search. The spread between sets is real and
follows how much of each run's time is spent retrieving rather than scoring.

One free control sits in the same logs: the arm that carries the flag's code but leaves it unset
(`retr-ms1` on CI-diapasef) takes 1,002 s per run against the baseline's 1,004 s. The branch costs
nothing when the flag is not given, which is the claim a hidden flag has to meet.

## The flag has no default on purpose

The right depth depends on the sample load and on the instrument, which is a property of the user's
run and of the user's budget, not a fact about the data that andes can read. A fixed 300 would be a
number fitted on this harness.

The change adds no constant of its own. The depth is the user's number, the pool follows it, and
nothing else in the diff holds a value.

## Hidden, or visible with its cost written down

A hidden flag that is off reaches nobody, so the depth has to end somewhere else. It should not end
as a default of 300: the right depth follows the sample load and the instrument, and a fixed 300
would be a number fitted on this harness, which is the kind of constant this change is written to
avoid.

The honest shape is a visible flag with no default and the measured trade in its own help: on
diaPASEF it is worth 7 to 27 % more precursors at an equal or lower measured FDP, on Orbitrap data it
is worth nothing on its own, and it costs about 1.5 times the wall time and up to 1.8 times the
memory. A user with timsTOF data can then take that trade knowingly. `--rescore-memory-gb` already
has that shape. Hidden is right only while the evidence is one decoy seed on most arms.

"Worth nothing on Orbitrap" needs the words "on its own". Read as a 2x2 with the peptide keep, the
same CI-exploris arms say the depth is worth -0.6 % alone and is what takes the keep from +7.0 % to
+13.7 %. The deeper pool is pure cost on that set until a downstream rule can use the extra
candidates. So the flag's help should say that the depth pays on diaPASEF alone, and elsewhere only
with something that uses the pool it buys. The reverse holds on dense diaPASEF, where raising the
depth cuts the keep's gain from +2.6 % to +0.5 %, so the two flags are not independent in either
direction. The 2x2 and its two limits are in `diapasef-contest-gap-20261227.md`.

One measurement argues against this flag existing at all on diaPASEF, and it belongs here rather
than in a footnote. On D8a, fourteen mobility slices with the fair vote reach 75,366 precursors at
alpha 0.005 and a paired FDP of 0.00444, where eight slices with depth 300 reach 73,921 at 0.00514,
and the slice arm spends 84 % of the wall time and 73 % of the memory. More precursors, a lower
measured FDP, less of both resources. The depth flag is beaten on its own set by cutting the
mobility axis finer. What keeps the case open is that the slice lever exists only on diaPASEF, that
fourteen is a fitted count until `--dia-mobility-slice-width` makes it portable, and that the slice
arms have one decoy seed each. The full table is in `fairvote-pr-draft.md`.

## Why the depth is needed at all, and what was measured against it

The flag exists because the vote cut keeps the candidates with the most matched ions, and a short
peptide has fewer ions to match. Two rules were measured against the flag, by instrumenting the cut
itself rather than by guessing:

**A tie rule cannot replace it.** At a depth of 100 and again at 300, nearly every cut lands inside a
tie (99.0 % and 99.7 % of the bound spectra), yet the ties are **0.1 %** of what the cut discards.
The candidates a deeper pool reaches are strictly weaker on the vote, not level with the last kept
one. At a depth of 300 the index still returns more candidates than the depth for 99.2 % of spectra.

**A fair vote helps but does not replace it.** Ranking the cut by a candidate's matched share of its
own possible ions, rather than by the raw count, gives 69,152 precursors against 66,681 on D8a at
alpha 0.005, with the measured paired entrapment FDP *lower* at 0.00424 against 0.00439, for 5 to
13 % more wall time and 3 to 5 % more memory across the arms measured. The depth flag alone reaches
73,921 on the same run, so the fair vote recovers about a third of what the deeper pool recovers. The
hypothesis that fixing the ranking would make this flag unnecessary was measured on all four
combinations and refuted.

The two overlap rather than add: on top of depth 300 the fair vote is worth +1.1 %, against +3.7 % at
the default depth, because a deeper pool already reaches many of the short peptides the unfair
ranking pushed below the cut. Both attack the same loss from different ends, and the depth flag
reaches further.

This section is in the draft because a reviewer should see the alternative that was measured against
the flag, and the result of that measurement, not only the flag.

## How the deeper pool pays, read from the rescorer's own weights

The rescorer writes its fitted weights to `*.percolator.weights.txt` next to every run. Summing the
absolute normalised weight by feature block, over the three cross-validation bins, on the first run of
each arm:

| set | arm | pass 1 | pass 2 | cross-run `dia_jf` |
|---|---|---|---|---|
| CI-diapasef | no depth flag | 55.9 % | 32.2 % | **3.7 %** |
| CI-diapasef | depth 300, one slice | 45.5 % | 27.8 % | **19.3 %** |
| CI-diapasef | depth 300, four slices | 50.7 % | 17.9 % | **26.9 %** |
| CI-exploris | no depth flag | 53.9 % | 35.3 % | **2.3 %** |
| CI-exploris | depth 300 | 54.5 % | 21.4 % | **17.7 %** |
| D1 | no depth flag | 58.1 % | 30.5 % | **3.9 %** |
| D1 | depth 300 | 54.1 % | 25.3 % | **12.5 %** |

Without the flag the cross-run block holds 2 to 4 % of the weight on all three sets. With it, 12 to
27 %. The deeper pool does not only add candidates; it gives cross-run transfer enough agreeing
candidates for the rescorer to lean on it, and the weight moves there from pass 2.

That also explains the instrument split reported above. On the single-run D8a set the cross-run block
is exactly 0.0 % of the weight and pass 1 takes 67 to 77 %, because there is no second run to borrow
from, and D8a is where the gain comes from slicing instead. Read this as the mechanism's direction,
not its size: a weight share is a statement about what the fitted model leans on, not a contribution
to any one identification, and each row is one run of one arm.

## State of the evidence

Measured on diaPASEF sets D8a, D6, D1 and CI-diapasef, and on CI-exploris and CI-astral as
controls, at one decoy seed for most arms. A default change needs multi-seed, cross-species and
entrapment validation first, which is why these flags are hidden and off.

## Verification of this branch

**Merge and formatting, re-checked against today's `main` (`f196dc33`).** `git merge-tree` reports
**0 conflicts** for this branch and for the four others in this series, so the merge claim is tested
rather than asserted. Per-file `rustfmt --check` on every `.rs` file this branch touches gives the
same count at the branch commit as at the base: 4 files, 3 flagged at both ends. The equality is the
result, not the count, because the repository carries no `rustfmt.toml` and `main` itself is not
clean under default settings, so only a difference from the base would mean this branch drifted.

The benchmark numbers come from commit `06bf126f`, built on `main` at `71c614be`. This branch holds
the same behaviour with no new constant, and two checks say so.

**The ratio removal changes nothing with the flag unset, proven at the source rather than by a run.**
Replaying the four original commits onto today's `main` and diffing against this branch leaves only
ratio-gated code: the flag, its doc, the `crowded_depth` function and its tests, and a restructure of
`retained_top_n` whose unset path is the same expression. Both read
`top_n.max(RERANK_POOL).max(fragment_index_top_k.unwrap_or(0))` when no ratio is given.

**A PIN comparison on this branch does not match the stored arm, and the cause is `main`, not this
change.** Job 62997445 reran one D6 file and wrote 394,752 rows against the stored run's 400,538, a
1.4 % difference; job 62997448 did the same for the keep branch, 3,852,095 against 3,918,221, 1.7 %.
Both new branches sit on `main` at `f196dc33` and the measured arms sit on `71c614be`, about thirty
commits earlier. So `main` itself moved the DIA result by over a per cent while this work was in
flight. That is worth stating in the pull request: the arms are consistent with each other because
every pair shares a base, and the absolute counts belong to the older base. The earlier branch
`fix/dia-retrieval-depth-clean` did reproduce the stored PIN exactly (400,538 rows, sha256
`7d34074bb8b4501c`, job 62774589) on that older base, which is what tied the cleaned history to the
benchmark.

- Build 62888762 (slot `rdk`, on today's `main`): 0 warnings, clippy clean with and without the
  bench features, both test suites passed.
- Build 62772968 (slot `rdc`, binary `a10a031b0f89d45c`, on `71c614be`): 0 warnings, clippy clean
  both ways, 360 + 1,297 tests passed.
- Job 62774589: one D6 run at depth 300 on the older base, identical PIN to `06bf126f`.
- Job 62779142: a row-level comparison of the depth-100 and depth-300 outputs on D6 and D8a, which
  is where the statement about substituted rows and unmoved scores comes from.
- Job 62785038: the accepted precursors of the two depths on D1, D6 and D8a, which is where the
  share of precursors absent from the shallower PIN comes from.

## Credit

OpenSWATH, mProphet and PyProphet for the peptide-centric DIA model, and OpenDIA for the benchmark
design that these arms follow.
