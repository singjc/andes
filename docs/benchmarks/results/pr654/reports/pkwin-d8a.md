# The winner columns on D8a: my prediction failed, and the dataset was the wrong one

Arm `pkwin-ms8-q0` (job 63368373), analysis 63377716, slot `pkwin` sha256 `9917b22eb5ecd838...`, from
branch `exp/dia-peak-winner` (`7d90c52d`). Raw output: `reports/pkwin-d8a-raw.md`.

Two new columns change the feature vector, so no count here compares with a PR table. Every figure
below compares groups of rows inside this one arm, which that caveat does not touch.

## What the columns say

122,930 accepted rows and 44,800 far rows, against 92,784 DIA-NN sequences. Of the far rows, **13,064
of 44,800 (29.2 %) lost at least one peak**, against 22,592 of 122,930 (18.4 %) of accepted rows. On the
rows that lost something:

| group | `p2_lose_margin` median | 90th percentile | `p2_lose_decoy` median |
|---|---|---|---|
| accepted | 3.917 | 9.691 | 0.5 |
| far | 4.053 | 10.04 | 0.5 |

**The decoy half of the prediction held exactly.** The PIN is 49.7 % decoy rows (3,824,661 against
3,869,783 target rows), and decoys take half of the contested peaks in both groups. Decoys win at the
rate their presence predicts, no more. There is no sign that decoys steal peaks from real precursors.

**The margin half of the prediction failed.** I wrote that `p2_lose_margin` on the far rows would be
small, under about 2 points, which would have made the loss close to a coin toss and the fix obvious.
It is **4.05**, twice that bound, and the 90th percentile is **10.04**. A row that loses a peak here
loses it to a claimant that scores clearly better.

**The figure that matters most is the one I did not predict at all: the two groups are the same.** The
margin differs by 0.14 points between accepted and far rows, which is 3 %. Whatever sends a row into
the far quarter, it is not the quality of the row that beat it on a peak.

## The dataset was the wrong one, and the report says how I know

> **Warning, added after the CI-diapasef arm (`pkwin-cidp.md`).** The 0.92 below holds only for
> `retr-ms4-k300` (four slices, depth 300, one run). At eight slices and default depth CI-diapasef
> separates by 0.00 too, so "the wrong dataset" was really the wrong configuration, and the right one
> gives the same answer as D8a.

The question came from `rejfeat`, which ranked `p2_lone_gap` first on **CI-diapasef** at 0.92 pooled
standard deviations. On D8a that same feature separates the two groups by **0.00**. The separator that
motivated the question does not separate on the set I measured, so this arm cannot answer the question
it was built for. I chose D8a because it holds one run and costs a sixth of the time. That saving bought
an answer to a different question.

What D8a says instead is worth keeping. The far rows there are not competition victims; they are rows
with **no pass-1 evidence at all**. Every leading separator is a pass-1 feature at median 0 for the far
group and a full value for the accepted group:

| feature | accepted median | far median | difference in pooled sd |
|---|---|---|---|
| `p1_dia_ion_frac` | 1 | 0 | 2.13 |
| `p1_andesms2_dia_sum3_explained` | 0.9595 | 0 | 2.07 |
| `p1_UniqueMatchFraction` | 1 | 0 | 2.05 |
| `p1_present` | 1 | 0 | 2.05 |
| `p1_dia_ms1_found` | 1 | 0 | 2.00 |

`p1_present` at median 0 says more than half of the far rows never appeared in pass 1. On D8a the far
quarter is a pass-1 absence problem. On CI-diapasef it is a peak competition problem. On SCIEX it is a
cross-run transfer problem. **Three sets, three populations**, which is the same lesson the SCIEX
feature ranking taught and which I have now learned a third time.

## Running it where the question lives

Arm `pkwin-ms8-q0` on CI-diapasef is job 63377802, with the analysis chained as 63377803 writing to
`cidp.md`. Six runs, about 7.5 hours. The prediction for that arm is unchanged from the one this arm
failed, because D8a did not test it: `p2_lose_decoy` near 0.5 and `p2_lose_margin` small on the far
rows. D8a's margin of 4 points is weak evidence against it, since those far rows are a different
population.

## Two instrument faults, both mine

**The first analysis run reported a table of noise and I nearly published it.** It matched 30 sequences
out of 92,784, because this script's copy of `strip_mods` dropped the line that removes the flanking
residues Percolator writes, so every `K.PEPTIDE.P` became `KPEPTIDEP` and matched nothing. `sxsplit2`
strips them and its numbers stand. The script now refuses to print a table when fewer than 500 rows
match in either group, with the reason, rather than printing medians over 25 rows.

**The CI-diapasef submission would have overwritten this report.** The script took an `OUT` name and
ignored it. Both are now fixed, and the D8a output is in this repository as
`reports/pkwin-d8a-raw.md` so the figures above can be checked against it.
