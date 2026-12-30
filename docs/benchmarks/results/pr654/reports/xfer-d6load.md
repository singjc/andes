# D6 by load: where do the safe borrowed rows come from?

One arm, `vnorm-ms8-v0`, four runs of the same sample at four loads. Entrapment is the
grader's `_p_target` rule and the share is N_E/N over rows accepted at q <= 0.01.

| load, ng | accepted | transferred | transferred share | entrapment, found | entrapment, transferred | ratio |
|---|---|---|---|---|---|---|
| 0.75 | 19,242 | 8,409 | **43.7 %** | 0.582 % | 0.464 % | **0.80x** |
| 1.5 | 19,557 | 6,521 | **33.3 %** | 0.453 % | 0.552 % | **1.22x** |
| 3.0 | 19,114 | 5,368 | **28.1 %** | 0.618 % | 0.466 % | **0.75x** |
| 15.0 | 22,729 | 2,973 | **13.1 %** | 0.552 % | 0.471 % | **0.85x** |

- 0.75 ng join coverage 100.0 %.
- 1.5 ng join coverage 100.0 %.
- 3.0 ng join coverage 100.0 %.
- 15.0 ng join coverage 100.0 %.

Read the transferred share down the table against the load. If it falls as the load rises, the
runs with least material borrow most. Read the ratio column for whether those borrowed rows are
the safe ones. A ratio below 1 at every load would refute the explanation this tests.

