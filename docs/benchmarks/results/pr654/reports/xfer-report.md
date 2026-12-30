# Do transferred rows cost accuracy where they are accepted?

Entrapment label is the grader's own rule: a protein name that ends with `_p_target`. The
share below is the FDRBench lower estimate, N_E/N, over the rows each arm accepts at
q <= 0.01, split by whether the row came from cross-run transfer.

## SCIEX PXD002952 (default depth, 1 slice)

From `study.HYE124_TTOF6600_32fix_lgillet_I150211_002.pin`.

Join coverage: 3,837,231 of 3,837,231 target PIN rows carry a q value, 100.0 %. A
figure well below 100 % means the two files do not key the same way and the table below
should not be read.

| rows | accepted | entrapment | share |
|---|---|---|---|
| found in this run | 30,840 | 128 | **0.415 %** |
| transferred | 10,581 | 81 | **0.766 %** |

Ratio, transferred against found in this run: **1.84x**


## CI-diapasef (depth 300, 4 slices)

From `study.LFQ_timsTOFPro_diaPASEF_Condition_A_Sample_Alpha_01.pin`.

Join coverage: 7,904,579 of 7,904,579 target PIN rows carry a q value, 100.0 %. A
figure well below 100 % means the two files do not key the same way and the table below
should not be read.

| rows | accepted | entrapment | share |
|---|---|---|---|
| found in this run | 53,838 | 232 | **0.431 %** |
| transferred | 4,877 | 61 | **1.251 %** |

Ratio, transferred against found in this run: **2.90x**


A ratio near 1 means transfer is as sound as a direct identification. A large ratio means the
transfer step needs its own error control, and that the retrieval-depth arms, which lean on
cross-run evidence three to ten times harder, should be re-read.

Limits: one run of each set, and the two sets differ in configuration as well as vendor. The
entrapment share is the lower estimate, not the paired one the headline numbers use.

