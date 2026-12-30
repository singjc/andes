# Does the keep change where the accepted rows come from?

Three matched keep pairs on the same CI-diapasef run, all at depth 300, at 1, 4 and 8 mobility
slices. Entrapment is the grader's `_p_target` rule and the share is N_E/N over rows accepted
at q <= 0.01.

| arm | accepted | transferred | transferred share | entrapment, found | entrapment, transferred | overall FDP |
|---|---|---|---|---|---|---|
| 1 slice, keep off | 34,500 | 9,342 | **27.1 %** | 0.477 % | 0.514 % | **0.487 %** |
| 1 slice, keep on | 35,458 | 9,548 | **26.9 %** | 0.463 % | 0.471 % | **0.465 %** |
| 4 slices, keep off | 58,715 | 4,877 | **8.3 %** | 0.431 % | 1.251 % | **0.499 %** |
| 4 slices, keep on | 60,109 | 5,228 | **8.7 %** | 0.472 % | 1.186 % | **0.534 %** |
| 8 slices, keep off | 70,664 | 9,744 | **13.8 %** | 0.414 % | 0.626 % | **0.443 %** |
| 8 slices, keep on | 71,985 | 10,084 | **14.0 %** | 0.446 % | 0.635 % | **0.472 %** |

- `1 slice, keep off` join coverage 100.0 %.
- `1 slice, keep on` join coverage 100.0 %.
- `4 slices, keep off` join coverage 100.0 %.
- `4 slices, keep on` join coverage 100.0 %.
- `8 slices, keep off` join coverage 100.0 %.
- `8 slices, keep on` join coverage 100.0 %.

| slices | transferred share, keep off | keep on | change |
|---|---|---|---|
| 1 slice | 27.1 % | 26.9 % | **-0.2 points** |
| 4 slices | 8.3 % | 8.7 % | **+0.4 points** |
| 8 slices | 13.8 % | 14.0 % | **+0.2 points** |

Limits: one run of one set, and the lower entrapment estimate rather than the paired one the
headline numbers use.

