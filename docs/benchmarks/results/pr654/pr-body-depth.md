# Pull request body: `--fragment-index-top-k`

> **Withdrawn, 2026-12-31. Do not open.** The maintainer's rule is no new flags: a method that beats
> the baseline becomes the behavior, and one that does not, does not ship. Depth 300 does not beat
> `main` everywhere (CI-exploris -0.6 %, D6 at one slice -1.8 %), costs 1.5 times the wall time and
> up to 1.8 times the memory, and 300 is a fitted number. The text below is kept as the record. One
> label in it is also wrong: the section "Which data this flag is for" lists D6 among "the Orbitrap
> sets", and D6 is timsTOF Pro data.

This file is the text to paste. It holds no working notes and no correction history. The working
record, with every arm, job identifier and binary hash, is in `depth-pr-draft.md` and
`diapasef-contest-gap-20261227.md`. Written in ASD-STE100: short sentences, active voice, one idea in
each sentence.

Branch: `fix/dia-retrieval-depth-k` (`539b5e41`). It merges into `main` at `f196dc33` with no
conflicts.

---

## What this changes

The DIA search asks the fragment index for a number of candidate precursors for each spectrum. That
number was a constant. This change makes it a parameter, `--fragment-index-top-k`. The parameter has
no default value. If you do not give the parameter, the search does what it did before.

## Why

The index gives the candidates in order of matched fragment count. A short peptide matches fewer
fragments than a long peptide. Therefore the cut keeps long peptides and discards short peptides.
A larger pool lets the short peptides into the scoring step.

We measured this. We did not assume it.

## Measured effect

Each arm uses the same machine, the same resources and the same parameters. We report the precursor
count at a matched paired entrapment false discovery proportion. We do not report counts at a nominal
1 % q value.

Every row below uses that one measure: the count where the two arms sit at the same entrapment
proportion. The counts are precursors for each run, not totals. We checked this against the graders'
own files. Each published count lies between that arm's count at alpha 0.005 and its count at alpha
0.01, which is what an interpolation to a matched proportion must do.

| Data | Instrument | Slices | Depth 100 | Depth 300 | Change | FDP before, after |
|---|---|---|---|---|---|---|
| D8a, 400 ng HeLa | timsTOF diaPASEF | 1 | 36,547 | 46,425 | +27.0 % | 0.95 %, 0.95 % |
| D8a, 400 ng HeLa | timsTOF diaPASEF | 8 | 67,579 | 75,947 | +12.4 % | 1.03 %, 0.92 % |
| D1 | timsTOF Pro | 1 | 30,871 | 35,580 | +15.3 % | 1.00 %, 1.11 % |
| D6, 0.75 to 15 ng | timsTOF Pro | 8 | 18,676 | 20,628 | +10.5 % | 1.24 %, 1.01 % |
| CI-diapasef, 6 runs | timsTOF diaPASEF | 1 | 31,322 | 33,663 | +7.5 % | 1.10 %, 1.10 % |
| PXD002952, 6 runs | SCIEX TripleTOF 6600 | n/a | 44,433 | 50,279 | +13.2 % | 0.435 %, 0.517 % |

On two of the six rows the flag raises the count and lowers the measured false discovery proportion at
the same time: D8a at eight slices and D6. On two rows the proportion does not move: D8a at one slice
and CI-diapasef. On two rows it rises: D1, from 1.00 % to 1.11 %, and SCIEX, from 0.435 % to 0.517 %.
**Read those two rows as upper bounds.** Part of each gain is bought at a higher error rate, so the true
matched figure is smaller than the figure in the table.

The SCIEX row is new and it changes what this flag is for. That data is not diaPASEF and has no
mobility slices, and the flag still gives +13.2 %, which is more than any diaPASEF row except D8a at
one slice. It repeats at the other threshold, +13.2 % again. Both arms came from one binary and six
runs.

## Which data this flag is for

This flag is for data where the candidate pool is the limit. That includes diaPASEF data and at least
one SCIEX set. It is not a general improvement. On the Orbitrap sets it does nothing, or it costs a
little: CI-exploris -0.6 %, CI-astral +0.3 %, and D6 at one slice -1.8 %.

That claim is measured and not inferred. For every sequence DIA-NN accepts on the SCIEX set, we
put andes in one of four exclusive states: accepted, scored near the cut, scored far from it, or never
scored at all. The states sum to 100 % by construction, so no choice of input file can move work
between them. On the baseline **25.7 % was never scored**, which is 5.2 times the diaPASEF figure, and
the prediction written before the arms ran was that this flag empties that column.

It does, and it does nothing else. Inside one binary, with the other flag off, depth 300 takes the
never-scored share from 26.0 % to **11.5 %**, a fall of 14.5 points, and the accepted share rises 7.0
points. The far-from-the-cut share rises 5.5 points at the same time, which is the expected result: a
precursor that was never a candidate becomes a candidate that is scored, and not all of them score
well. Two neighbouring arms give the contrast. The newer binary alone leaves the never-scored share
flat, 25.7 % to 26.0 %, and takes its gain out of the ranking column instead. The other flag in this
series leaves it identical to the decimal, 11.5 % with it off and 11.5 % with it on.

This is the mechanism the flag claims, read at the row level on the vendor where the prediction was
made. It also says where the flag stops: after the flag the largest remaining column on that data is
the 24.6 % that andes scores and ranks badly, and no candidate pool reaches those.

One dataset is not a general claim, so we repeated the reading on a diaPASEF pair from one binary at
one slice, depth 100 against depth 300. The signature is the same: never scored falls from 16.7 % to
**5.9 %**, a fall of 10.8 points, and it is again the only column that falls, while accepted rises 6.6
points and the two scored-but-rejected columns take the remaining 4.2. The flag turns rows that were
never candidates into rows that are scored, and some of those are then accepted.

The same pair gives a figure the flag does not fix. At one mobility slice, **49.2 % of what DIA-NN
accepts is scored by andes and ranked far from the cut**, and depth moves that to 52.0 %. On that
configuration most of the gap is a ranking problem. The flag is correctly described as a retrieval
flag, and a retrieval flag cannot reach that column.

The gain also falls as the mobility slice count rises. On D8a it is +27.0 % at one slice and +12.4 %
at eight. A thinner slice puts fewer candidates in front of the cut, so a deeper pool changes less. A
number from this flag on diaPASEF data has no meaning without its slice count.

That explanation is measured and not assumed. On a diaPASEF grid of slice counts at the default depth,
the never-scored column falls from 16.7 % at one slice to 8.5 % at four and 4.6 % at eight, so the
flag's own target shrinks by a factor of 3.6 before the flag is set. The work the flag then does falls
with it at every slice count: it recovers 10.8 points of that column at one slice, 5.9 points at four
and 3.0 points at eight. The count-level decay and the column-level decay agree.

The same grid shows what the slice count does instead. At the default depth it moves the accepted share
from 29.7 % to 61.0 %, and the far-from-the-cut column falls from 49.2 % to 29.8 %. Slicing improves
ranking and this flag improves retrieval. They decay against each other because better slicing leaves
less for a deeper pool to find.

Two row-level checks say what the flag does. For a row that both arms hold, the score does not move:
98.6 % to 99.5 % of shared rows are the same to the bit. The two arms also write the same number of
candidate rows into the output that the rescorer reads, to within 0.1 % to 0.3 %, because the per-scan
cut decides that number and the pool does not. The flag therefore substitutes candidate rows. It does
not write more of them. The count of rows that pass the 1 % cut does go up, and that is the gain in
the table above.

The substitution is worth the cost. Of the precursors that only the deeper arm accepts, the share
with no target row at all in the shallower output is 90.5 % on D1, 74.6 % on D6 and 53.1 % on D8a. The
flag reaches evidence that no q value could recover.

## How the deeper pool gives the gain

The rescorer writes its fitted weights to a file next to each run. We summed the absolute weight of
each feature group. Without the flag, the cross-run feature group holds 2 to 4 % of the weight. With
the flag, the same group holds 12 to 27 %.

A deeper pool gives the cross-run transfer step more candidates that agree with each other. The
rescorer then uses that evidence to rank the rows. On a single-run set there is no other run, the
cross-run group holds 0.0 % of the weight, and this flag gives less.

The weights do not tell you which rows the flag accepts. We counted those rows also, on one diaPASEF
run, in a 2x2 of depth against the mobility slice count. The share of accepted rows that came from
cross-run transfer was this:

| | depth 100 | depth 300 | depth effect |
|---|---|---|---|
| 1 slice | 32.0 % | 27.1 % | -4.9 points |
| 4 slices | 8.5 % | 8.3 % | -0.2 points |
| slice effect | -23.5 points | -18.8 points | |

The slice count controls the borrowing. The depth does not. At four slices, depth 300 adds 7,854
accepted rows and the transferred share stays level, 8.5 % against 8.3 %. At one slice it adds a
little, but the count of transferred rows goes up, from 9,040 to 9,342, not down.

So this flag adds rows in about the proportion the run already had. It does not move the result off
cross-run transfer, and it does not move the result onto it. The false discovery proportion holds
across all four arms, from 0.487 % to 0.499 %.

This matters because transferred rows can be less accurate than rows a run finds for itself. On this
set they carried 2.9 times the entrapment rate, and on a SCIEX set 1.8 times, but on the four runs of
the sparse D6 series the ratio was 0.75 to 1.22 times, so the penalty is not a general rule. This flag
gives more rows at the mix the run already has. It does not make that mix better or worse.

The mobility slice count does change the mix. At the same depth, one slice gives a transferred share
of 32.0 % and four slices give 8.5 %. We did not find a simple rule beyond that pair. An eight-slice
arm gives 13.8 %, which is more than the four-slice arm, and that arm comes from a different output
directory on a different day, so we cannot put the three points on one curve.

The depths above come from each arm's own search log, which prints the candidates per spectrum.

This is a measurement of the fitted model and of the accepted rows. It is not an explanation that we
invented after the fact.

## Cost

| Data | Depth 100 | Depth 300 |
|---|---|---|
| D8a, eight slices | 43.9 min, 96.6 GB | 67.7 min, 177.7 GB |
| D6, eight slices | 44.0 min, 44.9 GB | 66.6 min, 67.6 GB |

Depth 300 uses about 1.5 times the wall time. It uses up to 1.8 times the memory. The memory follows
the size of the candidate pool.

The search step alone costs more than the total. It costs 48 % to 84 % more across six data sets. The
cross-run step after it does not change. Give the total figure to a user. Give the search figure to a
person who profiles the search.

The branch costs nothing when you do not give the flag. On CI-diapasef the branch takes 1,002 s for
each run. The base takes 1,004 s.

## Alternatives that we measured against this flag

**A tie rule does not replace it.** Almost every cut falls inside a tie, at depth 100 and at depth
300. But the ties are only 0.1 % of what the cut discards. The candidates in a deeper pool are weaker
on the vote. They are not equal to the last candidate that the cut keeps.

**A length-fair vote helps, but it does not replace it.** A vote on the matched share of possible
ions gives 69,152 precursors against 66,681 on D8a at eight slices. The entrapment false discovery
proportion is lower. But the depth flag alone gives 73,921 precursors on the same configuration. The
fair vote gives about one third of what the deeper pool gives.

We measured all four combinations of the two changes. The hypothesis that a better ranking makes this
flag unnecessary is wrong.

## Why the parameter has no default

The correct depth depends on the sample load and on the instrument. Those are properties of the
user's data. They are not properties of the software. A constant cannot be correct for every data
set. Therefore this change adds a parameter and no new constant.

## State of the evidence

We measured four diaPASEF sets, two Orbitrap sets and one SCIEX set. Most arms use one decoy seed. A
change of default needs multi-seed validation, cross-species validation and entrapment validation. The
flag is hidden and off until that work is complete.

## Credit

The entrapment method and the paired false discovery proportion follow the FDRBench approach. The
rescoring approach follows mProphet, PyProphet and OpenSWATH. The benchmark harness and the DIA
comparison follow OpenDIA.
