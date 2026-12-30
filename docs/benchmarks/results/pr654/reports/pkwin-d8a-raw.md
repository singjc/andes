# D8a: who wins the peaks the far rows lose

Arm `pkwin-ms8-q0`, built from `exp/dia-peak-winner`. DIA-NN report: `report.parquet`.

Two new columns change the feature vector, so no count here is comparable with a pull request
table. The comparison is between groups of rows inside this one arm.

DIA-NN sequences at 1 % q: 92,784

Accepted at 1 % q: 52,069. Scored and beyond q = 0.1: 23,674.

Features from `study.20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.pin`.

Decoy share of the PIN: 0.497 (3,824,661 decoy rows, 3,869,783 target rows). That is
the number `p2_lose_decoy` must be read against: a value near it means decoys win peaks at the
rate their presence predicts, and a value above it means they win more than their share.

Rows read: 122,930 accepted, 44,800 far.

## The two new columns

| column | accepted median | far median | far quartiles | difference in pooled sd |
|---|---|---|---|---|
| `p2_lose_decoy` | 0 | 0 | 0 to 0 | **0.00** |
| `p2_lose_margin` | 0 | 0 | 0 to 1.143 | **0.00** |
| `p2_lone_gap` | 0 | 0 | -0.8239 to 0 | **0.00** |
| `p2_shared` | 0 | 0 | 0 to 0.1429 | **0.00** |

## Rows that lost at least one peak

Far rows that lost a peak: 13,064 of 44,800. Accepted rows that lost a peak: 22,592 of 122,930.

| group | lose_margin median | lose_margin 90th pct | lose_decoy median |
|---|---|---|---|
| accepted | 3.917 | 9.691 | 0.5 |
| far | 4.053 | 10.04 | 0.5 |

## Every feature, ranked

| feature | accepted median | far median | difference in pooled sd |
|---|---|---|---|
| `p1_dia_ion_frac` | 1 | 0 | **2.13** |
| `p1_andesms2_dia_sum3_explained` | 0.9595 | 0 | **2.07** |
| `p1_UniqueMatchFraction` | 1 | 0 | **2.05** |
| `p1_present` | 1 | 0 | **2.05** |
| `p1_enzC` | 1 | 0 | **2.03** |
| `p1_enzN` | 1 | 0 | **2.03** |
| `p1_dia_ms1_found` | 1 | 0 | **2.00** |
| `charge2` | 0 | 1 | **2.00** |
| `p1_andesms2_pred_explained` | 0.8844 | 0 | **1.97** |
| `p1_dia_frag_log_int` | 3.225 | 0 | **1.80** |
| `p1_dia_ms1_iso_cos` | 0.7971 | 0 | **1.76** |
| `p1_dia_apex_frac` | 0.7815 | 0 | **1.75** |
| `p1_dia_ms1_log_int` | 3.21 | 0 | **1.68** |
| `p1_andesms2_cos_norm` | 0.6421 | 0 | **1.66** |
| `p1_mass` | 1289 | 0 | **1.61** |
| `p1_ExpMass` | 1289 | 0 | **1.61** |
| `p1_CalcMass` | 1289 | 0 | **1.61** |
| `p1_peplen` | 13 | 0 | **1.60** |
