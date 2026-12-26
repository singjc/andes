# diaPASEF: reading a fragment in the mobility band of its own precursor

Date 2026-12-26. Branch `exp/dia-im-fragments` (singjc/andes), commit `71a36ecf`. Bench PR 654,
96 threads, 1 TB node, identical resources and parameters for every arm.

## What was changed

The first mobility experiment described the fragment 1/K0 to the rescoring model and measured
negative (`fragment-mobility-20261226.md`). This one changes the extraction instead. With
`--dia-fragment-mobility` pass 2 reads each fragment in a narrow 1/K0 band around its own
precursor's measured 1/K0:

- `Window::k0` carries the 1/K0 range of the slice, `Window::band()` is that range divided by 9,
  floored at 0.015 Vs/cm2, which is about three times a run's measured fragment 1/K0 spread.
- `Window::peak(c, mz, k0)` prefers peaks inside the band, and falls back to the whole window when
  the band holds no peak, so a row with a wrong or missing 1/K0 loses no evidence.
- The row's target 1/K0 is the MS1 apex 1/K0 at the pass-1 apex, measured with the pilot MS1
  tolerance and half-window because the run geometry is not fitted yet.

The peaks themselves are still summed over the whole mobility window, as before. Only the choice of
which peak answers a fragment query changed.

## Result

Precursors per run at the largest q cut whose paired entrapment FDP (FDRBench) is at most 1 %.

| Set | Arm | Prec/run at matched FDP | Paired FDP at 1 % q | Wall (min) | Peak RSS (GB) |
|---|---|---|---|---|---|
| D6 | main-ms1 | 11,271 | 0.99 % | 26.3 | 17.1 |
| D6 | fragim2-ms1-fim (feature columns) | 10,644 | 1.21 % | 23.0 | 17.7 |
| D6 | fragband-ms1-fim (band + columns) | 10,898 | 1.02 % | 22.7 | 17.9 |
| D6 | main-ms8 | 18,676 | 1.24 % | 44.0 | 44.9 |
| D6 | DIA-NN 2.7.0 | 23,895 | 0.34 % | 20.3 | 24.7 |
| D8a | main-ms1 | 36,547 | 0.95 % | 34.0 | 51.1 |
| D8a | fragim2-ms1-fim | 36,504 | 0.86 % | 35.3 | 61.8 |
| D8a | fragband-ms1-fim | 36,505 | 0.89 % | 35.8 | 62.1 |
| D8a | main-ms8 | 67,579 | 1.03 % | 43.9 | 96.6 |
| D8a | DIA-NN 2.7.0 | 112,128 | 0.87 % | 21.5 | 48.7 |

Banded extraction is flat on D8a and 3.3 % below `main` on D6. It is not the lever.

The two arms are confounded: `fragband-ms1-fim` carries both the band and the feature columns, and
the columns alone cost 5.6 % on D6. To separate them the columns were removed (commit `0e35ea55`)
and a band-only arm was measured.

## Band only, with the feature columns removed: also NEGATIVE

| Set | Arm | Prec/run at matched FDP | Paired FDP at 1 % q | Wall (min) |
|---|---|---|---|---|
| D6 | main-ms1 | 11,271 | 0.99 % | 26.3 |
| D6 | fragband2-ms1-fim (band only) | 10,556 (-6.3 %) | 1.13 % | 23.6 |
| D8a | main-ms1 | 36,547 | 0.95 % | 34.0 |
| D8a | fragband2-ms1-fim (band only) | 36,465 (flat) | 0.91 % | 33.1 |

So the band on its own is as bad on D6 as the feature columns were, and flat on D8a. Neither half of
the fragment-mobility idea helps. `--dia-fragment-mobility` stays off by default, and the branch is
a negative result end to end. Jobs 61672718 and 61672719, graded into `r96/eval/gate/`.

## Why this was expected to be weak

The band selects among peaks that were already summed over the whole mobility window. A co-isolated
ion that overlaps the precursor in m/z within the fragment tolerance usually produced one summed
peak, not two, so there is nothing in the band for the band to choose between. The selection only
bites where two centroids survive within the tolerance, which is a small share of the matches. The
real analogue of DIA-NN's extraction is to split an MS2 peak into its mobility components, the way
`centroid_frame` already does for MS1, and then let a precursor-centred match pick its own
component. That changes every intensity pass 1 sees and has to be measured as its own variable.

## Jobs and paths

Build 61662325 (slot `fim`). Benchmark 61663014 (fragband-ms1-fim D6), 61663015 (fragband-ms1-fim
D8a). Grading 61666418 and 61667648, into `r96/eval/band/`.
