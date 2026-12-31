# CI-diapasef: who wins the peaks the far rows lose

Arm `pkwin-ms8-q0`, built from `exp/dia-peak-winner`. DIA-NN report: `report.parquet`.

Two new columns change the feature vector, so no count here is comparable with a pull request
table. The comparison is between groups of rows inside this one arm.

DIA-NN sequences at 1 % q: 83,151

Accepted at 1 % q: 55,286. Scored and beyond q = 0.1: 18,255.

Features from `study.LFQ_timsTOFPro_diaPASEF_Condition_A_Sample_Alpha_01.pin`.

Decoy share of the PIN: 0.499 (6,958,877 decoy rows, 6,996,785 target rows). That is
the number `p2_lose_decoy` must be read against: a value near it means decoys win peaks at the
rate their presence predicts, and a value above it means they win more than their share.

Rows read: 162,974 accepted, 44,556 far.

## The two new columns

| column | accepted median | far median | far quartiles | difference in pooled sd |
|---|---|---|---|---|
| `p2_lose_decoy` | 0 | 0 | 0 to 0 | **0.00** |
| `p2_lose_margin` | 0 | 0 | 0 to 2.923 | **0.00** |
| `p2_lone_gap` | 0 | 0 | -0.6332 to 0 | **0.00** |
| `p2_shared` | 0 | 0 | 0 to 0.2222 | **0.00** |

## Rows that lost at least one peak

Far rows that lost a peak: 19,078 of 44,556. Accepted rows that lost a peak: 48,646 of 162,974.

| group | lose_margin median | lose_margin 90th pct | lose_decoy median |
|---|---|---|---|
| accepted | 3.25 | 8.216 | 0.5 |
| far | 3.475 | 8.454 | 0.5 |

## Every feature, ranked

| feature | accepted median | far median | difference in pooled sd |
|---|---|---|---|
| `xfer` | 0 | 1 | **2.03** |
| `p2_dia_llr` | -3.277 | -50 | **1.67** |
| `pep_len` | 16 | 13 | **0.71** |
| `p2_ms1_ppm` | 2.458 | 3.487 | **0.63** |
| `p2_rterr` | 0.1845 | 0.3584 | **0.61** |
| `p2_any6` | 1 | 0.8333 | **0.60** |
| `p2_nall` | 8 | 6 | **0.59** |
| `p2_n6` | 4 | 3 | **0.56** |
| `p2_gap` | -2.139 | -4.857 | **0.51** |
| `p2_ms1_off` | 7 | 11 | **0.50** |
| `p2_angle` | 0.6426 | 0.5144 | **0.50** |
| `p2_expl` | 0.7285 | 0.6019 | **0.44** |
| `p2_lone` | -3.064 | -6.595 | **0.42** |
| `p2_llr` | -2.667 | -6.085 | **0.41** |
| `xr_max` | 2.181 | -0.6404 | **0.39** |
| `p2_cos_sum` | 0.8808 | 0.8171 | **0.38** |
| `p2_z` | 1.186 | 0.7623 | **0.38** |
| `p2_lsum3` | -8.498 | -17.14 | **0.35** |
