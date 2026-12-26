# Per-peak fragment mobility on diaPASEF: measured, negative

Branch `exp/dia-im-fragments` (singjc/andes), flag `--dia-fragment-mobility`, built as slot `fim`.
Measured against the same D6 benchmark as every other arm: 4 runs, 96 CPU, 400 GB, AMD EPYC 9555,
FDRBench entrapment, matched paired FDP.

## What was measured

| Arm | Binary | Prec/run at paired FDP <= 1 % | Prec/run at nominal 1 % q | Paired FDP | Wall (min) | Peak RSS (GB) |
|---|---|---|---|---|---|---|
| main-ms1 | `71c614be` | **11,271** | 11,271 | 0.99 % | 26.3 | 17.1 |
| fragim-ms1 (control, flag off) | `d63fad82` | 11,271 | 11,271 | 0.99 % | 25.9 | 16.9 |
| fragim-ms1-fim (first attempt, inert) | `d63fad82` | 11,271 | 11,271 | 0.99 % | 25.0 | 17.6 |
| fragim2-ms1-fim (columns reach the model) | `2aacf647` | **10,644** | 11,311 | 1.21 % | 23.0 | 17.7 |
| main-ms8 (8 mobility slices) | `71c614be` | 18,676 | 20,638 | 1.24 % | 44.0 | 44.9 |
| diann 2.7.0 | | 23,895 | 19,558 | 0.34 % | 20.3 | 24.7 |

D8a, the single 400 ng HeLa run, says the same with a flat sign instead of a negative one:

| Arm | Prec/run at paired FDP <= 1 % | Paired FDP | Wall (min) | Peak RSS (GB) |
|---|---|---|---|---|
| main-ms1 | 36,547 | 0.95 % | 34.0 | 51.1 |
| fragim2-ms1-fim | 36,504 | 0.86 % | 35.3 | 61.8 |
| main-ms8 | 67,579 | 1.03 % | 43.9 | 96.6 |
| diann 2.7.0 | 112,128 | 0.87 % | 21.5 | 48.7 |

On D8a the columns cost 43 precursors (-0.1 %, flat) and 10.7 GB of memory. The FDP came out a
little lower (0.86 % against 0.95 %), which is the only hint of signal in the whole experiment, and
it is well inside what one run can show.

The control with the flag off is bit identical to `main-ms1`, which is the expected outcome: with
the flag off the reader sums over mobility exactly as before.

## The first attempt measured nothing

`fragim-ms1-fim` came back bit identical to its control. The per-run logs proved the feature ran
(`run 0: fragment mobility offset +0.0022 Vs/cm2, sigma 0.0031 Vs/cm2 (pairs 514)`) and the stored
pass-2 parquet held the three columns, but the study-level PIN had the same 168 learned-score
features as the control. The cause: `quant extract` reads each run again from the settings stored in
its nominee table and writes the pass-2 table that `quant finalize` scores, and it read the run
without fragment mobility, so the columns were dropped before the precursor PIN. The read settings
now carry the flag, and the PIN has 171 features. The lesson is cheap to state and was expensive to
find: a new pass-2 column is only real when it survives the transfer.

## The honest result

With the columns in the model, D6 gains 40 precursors at nominal 1 % q (11,311 against 11,271) and
loses 627 at matched paired FDP (10,644 against 11,271, -5.6 %), because the measured FDP rose from
0.99 % to 1.21 %. The three columns are not discriminating; they let the model accept more rows than
the entrapment supports.

Why this is believable rather than a bug:

1. At one mobility slice a peak's mean 1/K0 is taken over the whole window. When a true fragment is
   weaker than a co-isolated ion at the same m/z, the mean follows the interferer, so the feature is
   least informative for the rows that most need help. Exactly the rows that slicing rescues.
2. The spread column has the same weakness: an interference-only peak group can be tight in mobility
   if one foreign precursor dominates the window.
3. The run calibration is sane (offset +0.002 Vs/cm2, sigma 0.002 to 0.005, 154 to 864 pairs), so
   the measurement of the quantity is fine. It is the quantity that carries little signal.

Cost, for the record: +0.6 GB peak RSS on D6 (17.1 to 17.7) and no wall-time cost (23.0 against 26.3
min, inside run-to-run spread). So the mechanism is cheap. It just does not pay.

## What this rules in and out

Ruled out: a mean 1/K0 per summed peak as a rescoring feature. Adding it as a column does not
approach what slicing does (18,676 against 11,271 on D6).

Still open, in the order the evidence supports:

1. **Split the peak, do not summarise it.** `centroid_frame` already splits an MS1 peak into its
   mobility components, and the MS2 path can do the same. Then a fragment at a different 1/K0 is a
   different peak, and a precursor-centred match picks its own component instead of a blend. That is
   DIA-NN's extraction, and it is the version that should have been tried if the cheap one failed.
   It changes every intensity pass 1 sees, so it has to be measured as its own variable.
2. **Narrow-band extraction in pass 2.** `Window::peak` takes the most intense peak within the m/z
   tolerance; with split components it could take the one nearest the precursor's calibrated 1/K0,
   or sum only the components inside a band. This is where interference is actually removed, as
   opposed to being described by a feature.
3. **A second pass for single runs.** D8a is one run and reaches 60 % of DIA-NN at eight slices,
   while DIA-NN's `--reanalyse` builds an empirical library from that same run. This is a different
   lever and probably a larger one on single-run sets.

## Jobs and paths

Builds 61649148 and 61654470 (slot `fim`, binaries `277e08be...` and `b561f878...`). Benchmark
61650481 (fragim-ms1-fim D6), 61650482 (fragim-ms1 D6), 61650483 (fragim-ms1-fim D8a), 61656010
(fragim2-ms1-fim D6), 61656011 (fragim2-ms1-fim D8a). Grading 61653303 and 61658753, into
`r96/eval/fim/D6.json`.
