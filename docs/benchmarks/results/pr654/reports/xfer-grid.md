# Depth or slices: which one stops the borrowing?

A full 2x2 on the same CI-diapasef run. Every depth is read from each arm's own search log,
not from its directory name. Entrapment is the grader's `_p_target` rule and the share is
N_E/N over rows accepted at q <= 0.01.

| arm | accepted | transferred | transferred share | entrapment, found | entrapment, transferred | overall FDP |
|---|---|---|---|---|---|---|
| 1 slice, depth 100 | 28,235 | 9,040 | **32.0 %** | 0.427 % | 0.642 % | **0.496 %** |
| 1 slice, depth 300 | 34,500 | 9,342 | **27.1 %** | 0.477 % | 0.514 % | **0.487 %** |
| 4 slices, depth 100 | 50,861 | 4,335 | **8.5 %** | 0.415 % | 1.269 % | **0.488 %** |
| 4 slices, depth 300 | 58,715 | 4,877 | **8.3 %** | 0.431 % | 1.251 % | **0.499 %** |

- `1 slice, depth 100` join coverage 100.0 %.
- `1 slice, depth 300` join coverage 100.0 %.
- `4 slices, depth 100` join coverage 100.0 %.
- `4 slices, depth 300` join coverage 100.0 %.

Transferred share of accepted rows, as a 2x2 in points:

| | depth 100 | depth 300 | depth effect |
|---|---|---|---|
| 1 slice | 32.0 % | 27.1 % | **-4.9** |
| 4 slices | 8.5 % | 8.3 % | **-0.2** |
| slice effect | **-23.5** | **-18.8** | |

The two margins say which setting stops the borrowing. If the depth column moves and the
slice row does not, depth owns the effect, and the caveat on the earlier pair is answered.

Limits: one run of one set, and the lower entrapment estimate rather than the paired one the
headline numbers use.

