# Peak winner on CI-diapasef: the thread closes

Arm `pkwin-ms8-q0` (job 63377802, slot `pkwin`, `exp/dia-peak-winner` at `7d90c52d`), eight slices,
default depth, six runs, 5 h 18 min wall, 110.6 GB peak. Analysis job 63377803. Raw output:
`pkwin-cidp-raw.md`. The `OUT=cidp` parameter did not reach the script, so on the cluster this report is
`eval/pkwin/report.md`. The D8a report it would have overwritten was already saved as `pkwin-d8a-raw.md`.

Two new columns change the feature vector, so this arm is a diagnostic. No count from it belongs in a
pull request table.

## Result

| measure | accepted | far | reading |
|---|---|---|---|
| rows read | 162,974 | 44,556 | |
| rows that lost at least one peak | 48,646 (29.8 %) | 19,078 (42.8 %) | far rows lose peaks more often |
| `p2_lose_margin` median, rows that lost a peak | 3.25 | 3.475 | **the same** |
| `p2_lose_margin` 90th percentile | 8.216 | 8.454 | **the same** |
| `p2_lose_decoy` median | 0.5 | 0.5 | decoys win at their 0.499 share of the PIN |
| `p2_lone_gap`, difference in pooled sd | | | **0.00** |

Both halves give the same answer as on D8a. Decoys win contested peaks at the rate their presence
predicts. The row that wins a peak outscores the loser by the same amount whether the loser is accepted
or far. **The winner does not tell the two groups apart on either diaPASEF set**, so no ranking fix
follows from these columns. The branch stays a diagnostic and the thread is closed.

## The question came from a mismatched configuration

The 0.92 sd that started this thread came from `rejfeat` on `retr-ms4-k300`: four slices, depth 300,
one run. This arm is eight slices, default depth, six runs. Here `p2_lone_gap` has median 0 in both
groups and separates by 0.00. The pkwin-d8a report called CI-diapasef "the set where the separator
separates". That was true only at the configuration rejfeat used, and I compared across configurations
again, the same error that withdrew the equal far quarter. At eight slices the separator is gone on both
diaPASEF sets.

## What separates the far rows at eight slices

| feature | accepted median | far median | difference in pooled sd |
|---|---|---|---|
| `xfer` | 0 | 1 | **2.03** |
| `p2_dia_llr` | -3.277 | -50 | 1.67 |
| `pep_len` | 16 | 13 | 0.71 |
| `p2_ms1_ppm` | 2.458 | 3.487 | 0.63 |
| `p2_rterr` | 0.1845 | 0.3584 | 0.61 |

The leading separator is `xfer`: the median far row is a transferred row. That is the SCIEX picture
(`xfer` 2.06 sd in `sxfeat`), now on diaPASEF at eight slices. So the far quarter on CI-diapasef at eight
slices is mostly rows that cross-run transfer wrote, not peaks lost in competition. Three populations
across the three sets read so far: transfer on SCIEX and on CI-diapasef at eight slices, pass-1 absence on
D8a.
