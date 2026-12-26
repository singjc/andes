# diaPASEF gap: where the mobility dimension enters andes today (2026-12-26)

Read of `origin/main` 71c614be while the re-measure arms run.

## Where 1/K0 is used

| Stage | Use of mobility |
|---|---|
| Reader (`crates/input/src/timstof/ms2.rs`) | `mobility_slices(begin, end, n)` cuts each isolation window's TIMS scan range into `n` fixed bands, each 2/(n+1) of the range, overlapping by half. Each band becomes its own spectrum. |
| MS1 gate (`dia.rs`) | A candidate's monoisotopic MS1 peak must fall inside the scan's mobility slice, widened by a margin learned from the run's RT anchors. |
| Pass 2 (`dia/pass2/mobility.rs`) | `p2_im_err` and `p2_im_missing`: measured apex 1/K0 against the andes-ccs prediction, under a per-run L1 calibration. Rescoring feature only. |
| Charge siblings (`dia/pass2/place.rs`) | A sibling charge is placed in the mobility slice of its predicted 1/K0. |
| Pool LLR (`dia/llr.rs`), fragment traces, quantities | No mobility term. They work on whatever spectrum the reader produced, so the effective mobility window is the slice width. |

## The structural difference from DIA-NN

DIA-NN extracts each precursor's fragment chromatograms inside a narrow 1/K0 band centred on
**that precursor's own** mobility. andes uses a **fixed grid** of bands chosen before any
precursor is known, so:

- At `--dia-mobility-slices 1` the band is the whole window: a diaPASEF window spectrum holds
  about 10,600 peaks, which is maximal co-isolation.
- At 8 slices a band is still 2/9 of the window, far wider than a precursor's own peak, and a
  precursor whose 1/K0 sits near a band edge is split across two spectra.
- Raising `n` cuts interference but multiplies the spectrum count, so search cost and memory grow
  with it (ms8 peaked at 282 GB on D8a, ms16 ran out of memory at 400 GB on three of four sets).

## Hypotheses to test after the re-measure

1. **Per-peak mobility, then precursor-centred fragment matching.** Today `ms2_peaks` calls
   `sum_over_mobility(tof, intensity)` (`crates/input/src/timstof/ms1.rs:10`), which sums every
   TIMS scan of the slice into one TOF profile and throws the scan index away, so a fragment peak
   has no 1/K0. Pass 2 already knows each nominee's predicted and measured 1/K0, so the missing
   piece is on the reader side. Sketch:
   - `push_scan_range` already appends scan by scan, so build a parallel scan-index array.
   - After `centroid_profile`, give each centroid the intensity-weighted mean scan index over its
     TOF range, which needs no change to the centroiding itself.
   - Convert that index to 1/K0 with the frame's `TimsCalibration` and carry it as an optional
     per-peak vector on `Spectrum`.
   - Pass 2 (and later the pool LLR) then weights or rejects a matched fragment by
     |peak 1/K0 - precursor 1/K0|.
   This gives DIA-NN's discriminating signal without multiplying the spectrum count, so it does
   not pay the N-fold search cost and memory of slicing.
2. **Slice count only for tracing.** Cheaper variant: search at 8 slices, trace at a finer grid.
3. **D8a is a single run**, so it has no cross-run transfer and no cross-run columns, while
   DIA-NN's `--reanalyse` still builds an empirical library from that one run. Part of the 34k vs
   112k gap on D8a is the missing second pass, not mobility.

## Hypothesis 1, implemented

Branch `exp/dia-im-fragments` of singjc/andes, behind `--dia-fragment-mobility` (off by default).
It follows the sketch above, with one deliberate difference: the peak list does not change.

| Piece | Where | What it does |
|---|---|---|
| `centroid_scan_range_mean_scan` | `crates/input/src/timstof/ms1.rs` | Centroids the scans of one window exactly as the summed path does, and also returns the intensity-weighted mean scan of each centroid |
| `Spectrum::peak_mobility` | `crates/model/src/spectrum.rs` | 1/K0 per peak, aligned with `peaks`; empty for every other reader |
| `TimsTofReader::with_ms2_mobility` | `crates/input/src/timstof.rs` | Turns it on; for DIA windows only, which hold one frame per precursor |
| `Window::peak_k0`, `mobility::fragment_mobility` | `crates/andes/src/bin/andes/dia/pass2*` | Intensity-weighted mean 1/K0 of a row's matched fragments at its apex, and their spread |
| `p2_fim_err`, `p2_fim_missing`, `p2_fim_sd` | `mobility::FRAG_COLUMNS` | The mean against the measured apex 1/K0 of the precursor, in robust standard deviations of that difference over the run's own confident targets, plus the spread |

Why the peaks stay summed: splitting a peak into its mobility components (which `centroid_frame`
already does for MS1) changes every intensity pass 1 sees, so the pool, the top-N retention and the
pass-1 LLR would all move at once. A mean 1/K0 per peak is additive: with the flag off nothing
changes, and with it on only the three new columns are added, so a measurement isolates one
variable. The cost is that two ions of one m/z at different 1/K0 still share a peak, and their mean
sits between them. The split version is the next step if the mean is not enough.

The calibration is self-referential and needs no CCS prediction: the offset and spread of
(fragment mean 1/K0 - precursor apex 1/K0) come from the run's own confident targets, so a
systematic difference between the two measurements cancels. A row keeps `p2_fim_missing` = 1 and
the median error when either value is absent, label blind, as `p2_im_*` does.

What the measurement has to beat on D6 (precursors per run at matched paired FDP <= 1 %):
`main-ms1` 11,271 at 17.1 GB, against `main-ms8` 18,676 at 44.9 GB and DIA-NN 23,895 at 24.7 GB.
