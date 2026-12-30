# Does retrieval depth buy its rows from cross-run transfer?

One matched pair, the same CI-diapasef run, flag off against depth 300. Entrapment is the
grader's `_p_target` rule and the share is N_E/N over rows accepted at q <= 0.01.

| arm | accepted | transferred | transferred share | entrapment, found | entrapment, transferred | overall FDP |
|---|---|---|---|---|---|---|
| CI-diapasef, flag off | 28,235 | 9,040 | **32.0 %** | 0.427 % | 0.642 % | **0.496 %** |
| CI-diapasef, depth 300 | 58,715 | 4,877 | **8.3 %** | 0.431 % | 1.251 % | **0.499 %** |

- `CI-diapasef, flag off` join coverage 100.0 %.
- `CI-diapasef, depth 300` join coverage 100.0 %.

Transferred share of accepted rows: 32.0 % with the flag off, 8.3 % at depth 300,
a change of -23.7 points.

Limits: one run of one set, and the lower entrapment estimate rather than the paired one the
headline numbers use.

