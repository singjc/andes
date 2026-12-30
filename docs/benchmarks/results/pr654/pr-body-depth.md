# Pull request body: `--fragment-index-top-k`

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

| Data | Instrument | Slices | Depth 100 | Depth 300 | Change | FDP before, after |
|---|---|---|---|---|---|---|
| D8a, 400 ng HeLa | timsTOF diaPASEF | 1 | 36,547 | 46,425 | +27.0 % | 0.95 %, 0.95 % |
| D8a, 400 ng HeLa | timsTOF diaPASEF | 8 | 67,579 | 75,947 | +12.4 % | 1.03 %, 0.92 % |
| D1 | timsTOF Pro | 1 | 30,871 | 35,580 | +15.3 % | 1.00 %, 1.11 % |
| D6, 0.75 to 15 ng | timsTOF Pro | 8 | 18,676 | 20,628 | +10.5 % | 1.24 %, 1.01 % |
| CI-diapasef, 6 runs | timsTOF diaPASEF | 1 | 31,322 | 33,663 | +7.5 % | 1.10 %, 1.10 % |

On the two diaPASEF sets the flag raises the count and lowers the measured false discovery proportion
at the same time.

The flag is for diaPASEF data. On the other sets it does nothing, or it costs a little: CI-exploris
-0.6 %, CI-astral +0.3 %, and D6 at one slice -1.8 %. Do not read this flag as a general improvement.

Two row-level checks say what the flag does. For a row that both arms hold, the score does not move:
98.6 % to 99.5 % of shared rows are the same to the bit. The two arms also write the same number of
rows, to within 0.1 % to 0.3 %, because the per-scan cut decides that number and the pool does not.
The flag therefore substitutes rows. It does not add rows.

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

The weights do not tell you which rows the flag accepts. We counted those rows also. On one diaPASEF
run, the rows that came from cross-run transfer were 32.0 % of all accepted rows in the shallow arm.
In the deeper arm they were 8.3 %. The count of transferred rows went down from 9,040 to 4,877, and
the count of all accepted rows went up from 28,235 to 58,715. The false discovery proportion did not
move: 0.496 % against 0.499 %.

So the deeper pool does not add borrowed rows. Each run finds for itself what it had to borrow before.
This is important, because transferred rows are less accurate than rows that a run finds for itself.
In the same measurement they carried 1.8 to 2.9 times the entrapment rate. The deeper pool makes the
result depend less on them.

The two arms in that count differ in two settings, the retrieval depth and the number of mobility
slices. We have no arm that changes only one of the two on this data. The row counts above are
therefore a property of the deeper configuration, not of the depth parameter alone.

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

We measured four diaPASEF sets and two Orbitrap sets. Most arms use one decoy seed. A change of
default needs multi-seed validation, cross-species validation and entrapment validation. The flag is
hidden and off until that work is complete.

## Credit

The entrapment method and the paired false discovery proportion follow the FDRBench approach. The
rescoring approach follows mProphet, PyProphet and OpenSWATH. The benchmark harness and the DIA
comparison follow OpenDIA.
