# Pull request body: split diaPASEF windows into 14 mobility slices by default

This file is the text to paste. The working record, with every arm, job identifier and binary hash, is
in the README of this directory. Written in ASD-STE100.

Branch: `exp/dia-slices-default` (`c50b232c`), off `main`.

**Status: draft. One arm (20 slices on CI-diapasef, job 63609288) can change the count from 14 to 20.
Not opened: it waits for that arm, for the check that the peptidoform keep (`pr-body-keep.md`) does
not lose at 14 slices (arms 63635067, 63635069, 63635071), and for the maintainers' approval.**

---

## What this changes

On diaPASEF data, `main` searches each isolation window as one spectrum over its full TIMS scan range.
`--dia-mobility-slices` already splits the window into N overlapping mobility slices. Each slice is a
separate spectrum, so each spectrum mixes fewer co-isolated peptides. The default was 1, which turns
this off.

This change sets the default to 14. It adds no flag and no new code path. It has no effect on mzML,
`.raw` or ddaPASEF data.

## Measured effect against `main`

One binary for all arms. The same machine, resources and parameters; only the slice count changes.
Each count is precursors for each run. Each step is matched to the step before it, at that arm's
paired entrapment false discovery proportion (FDRBench).

| Step | D6 (timsTOF Pro) | D1 (timsTOF Pro) | CI-diapasef |
|---|---|---|---|
| 1 to 8 slices | +51.8 % | +144.0 % | +139.2 % |
| 8 to 14 slices | +12.2 % | +17.5 % | +16.4 % |
| 14 to 20 slices | +4.0 % | +7.8 % | pending |

Counts at alpha 0.005, with the measured proportion:

| Data | 1 slice (`main`) | 14 slices |
|---|---|---|
| D6 | 10,194 (0.446 %) | 18,610 (0.501 %) |
| D1 | 27,599 (0.485 %) | 78,972 (0.472 %) |
| CI-diapasef | 26,698 (0.503 %) | 74,293 (0.464 %) |

## Cost

| Data | Wall time, 1 to 14 slices | Peak memory, 1 to 14 slices |
|---|---|---|
| D6 | 27.1 to 63.8 min (2.35x) | 16.9 to 68.5 GB |
| D1 | 148.4 to 161.2 min (1.09x) | 62.4 to 128.9 GB |
| CI-diapasef | 308.4 to 377.9 min (1.23x) | 87.2 to 129.2 GB |

Memory is the largest cost. A six-run diaPASEF set at 14 slices needs about 130 GB. A user with less
memory can set `--dia-mobility-slices` lower.

## Why 14, and not a count from the data

We tried two ways to get the count from the data. Both failed:

1. A slice width proportional to each window's mobility span lost 10.1 % on D8a. The number of
   precursors in a window does not follow its span.
2. The MS1 gate learns a mobility margin from the calibration anchors. This margin increases with the
   slice count and has no knee where the gain stops. It cannot set the count.

So the count is one number for all runs. The gain per step decreases on every set. 14 is the largest
count that wins on all three sets measured so far.

## Credits

Entrapment FDP from FDRBench. Benchmark sets from OpenDIA. Comparison against DIA-NN 2.7.0.
