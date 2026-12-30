# Who wins the contested peaks? The code change the far quarter needed

Branch `exp/dia-peak-winner` (`7d90c52d`), off `origin/main` at `f196dc33`, pushed to the fork. It is
not a pull request candidate and it is not in either PR.

## Why this exists

The largest remaining gap is the quarter of DIA-NN sequences that andes scores and then ranks far from
the cut: about 25 to 29.8 % on CI-diapasef at eight slices, 49.2 % at one slice, and 21.9 % on SCIEX
after both flags. Four flags have failed to move it.

`sxfeat` and `rejfeat` named the separator on diaPASEF: `p2_lone_gap`, the loss a row takes when
another row claims its peaks more strongly, at 0.92 pooled standard deviations. That feature says a row
**lost** a peak competition. It does not say **what beat it**, and the whole question turns on that:

| what won the peak | reading |
|---|---|
| a decoy row | a ranking fault, and a fix exists |
| a target that scores barely better | a ranking fault, and a fix exists |
| a target that scores clearly better | honest ambiguity, and no flag helps |

I declined three times to answer this with a proxy from the files on disk, because every proxy I could
build would confuse the three cases. The answer needs the search to record it.

## What the change does

`share_peaks` already computes the answer and throws it away. Its owner map holds the winning row and
the winning score for every contested peak, so two columns come out of data the function already has:

| column | meaning |
|---|---|
| `p2_lose_decoy` | share of a row's lost peaks whose winner is a decoy row |
| `p2_lose_margin` | mean score of the winner minus this row's score, over lost peaks |

Both are zero for a row that loses nothing. That is also the value a row gets when every winner is a
target at an equal score, and `p2_shared` separates the two cases, because it is zero only in the first.

The function takes the decoy flag as a closure and not the nominee table, so it stays independent of
that table and a test can drive it directly. Two tests cover the columns: a target winner six points
better, and a decoy winner half a point better.

`cargo test -p andes --bin andes`: 1202 passed, 0 failed, 2 ignored. On the cluster, where the .NET
shim exists and the feature-gated readers compile, the slot build also ran both CI lint
configurations and the full suites: clippy rc=0 with `thermo timstof sciex` and rc=0 with default
features, 1402 andes tests and 382 input tests passing. That closes the `--all-features` gap this
machine cannot test.

## The caveat that decides how to read any arm from this branch

Two new columns enter the feature vector, so the rescorer sees a different input and fits a different
model. **An arm from this branch is a diagnostic and not a drop-in count comparison** with a baseline
arm. A count from it does not belong in either PR table.

That cuts both ways, and it is worth saying plainly. If the columns separate well, the gain in that arm
comes partly from the measurement itself, which is the honest version of a flag that works.

## What to run, and the prediction

The arm is D8a at eight mobility slices, job 63368373, with the analysis chained behind it as 63367380's
replacement, 63368374. The binary is slot `pkwin`, sha256 `9917b22eb5ecd838...`, built from this commit
and checked by the slot build: clippy clean with the benchmark features and with default features, the
two lint runs CI does, and 1402 andes tests and 382 input tests passing.

**The first submission failed in 0.01 seconds and the reason is worth recording.** I asked for
`-k300`, which sets `--fragment-index-top-k`. That flag belongs to the depth branch, and this branch is
off `origin/main`, so the binary rejected the argument. Depth is not part of this question, so the arm
runs at the default depth instead of rebasing onto the depth branch to keep a suffix I did not need.

The analysis script reads `p2_lose_decoy` and `p2_lose_margin` on the far rows against the accepted
rows, in the same way `rejfeat` read the other features. It prints the decoy share of the PIN, because
that is the number `p2_lose_decoy` must be read against, and it repeats the figures on rows that lost
at least one peak, because a row that lost nothing scores zero on both columns and would otherwise
dilute the medians.

**Prediction, written before any run.** The far rows lose their peaks mostly to **targets**, not to
decoys: I expect `p2_lose_decoy` near the decoy share of the candidate pool and not above it, because a
decoy that outscores a real precursor on its own peaks should be rare at this error rate. I expect
`p2_lose_margin` to be **small** on the far rows, under about 2 points, which would say the winners are
barely better and the loss is close to a coin toss. That combination is the ranking-fault case and it
has a fix: a row that loses a peak to a marginally better claimant should not lose the whole log term.

The failure mode that matters: if `p2_lose_margin` is large on the far rows, the winners are clearly
better, the quarter is honest ambiguity, and the right move is to stop trying to rescue it with
retrieval or ranking flags and say so in the record.
