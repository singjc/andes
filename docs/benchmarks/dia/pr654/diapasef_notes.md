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
