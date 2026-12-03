"""Audit calibrated RT centres without inferring the sign of p2_rterr.

Usage: peak_centres.py QUANT_DIR FINAL_PARQUET DIANN_REPORT [HALF_CYCLES]

Reconstruct pass2.rs::calibrate_rt from the saved own nominees. Transferred
predictions are mapped through the receiver's stored andes-rt calibration before
the same ridge is applied. Validate every reconstructed centre against the stored
absolute p2_rterr, allowing f32 output rounding. This is a diagnostic replay, not
an oracle search or an FDR estimate. RT disagreement does not establish which
engine is correct. Span boundaries remain approximate: half_cycles times the
cycle duration inferred from quantity windows, not exact raw scan boundaries.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes

AA = "ACDEFGHIKLMNPQRSTVWY"
RIDGE_LAMBDA = 1e-3
RT_TERMS = 24
MAD_TO_SD = 1.482602218505602
ROUNDING_TOL_MIN = 1e-4
QUANT_HALF_CYCLES = 2


def design(frame, pred=None):
    p = frame.pred_rt.to_numpy() if pred is None else np.asarray(pred)
    x = np.empty((len(frame), RT_TERMS), dtype=float)
    x[:, 0] = 1
    x[:, 1] = p
    x[:, 2] = p * p
    x[:, 3] = p * p * p
    for j, aa in enumerate(AA):
        x[:, 4 + j] = frame.seq.str.count(aa).to_numpy()
    return x


def ridge(own):
    mask = ~own.decoy & (own.dia_llr > 15) & ~own.rt_missing & np.isfinite(own.pred_rt)
    x = design(own[mask])
    if len(x) <= RT_TERMS:
        return None, 0.5, int(mask.sum())
    a = x.T @ x + RIDGE_LAMBDA * np.eye(RT_TERMS)
    beta = np.linalg.solve(a, x.T @ own.loc[mask, "apex_rt"].to_numpy())
    residual = own.loc[mask, "apex_rt"].to_numpy() - x @ beta
    upper_median = lambda v: np.partition(v, len(v) // 2)[len(v) // 2]
    sigma = (MAD_TO_SD * upper_median(np.abs(residual - upper_median(residual)))
             if len(residual) >= 50 else 0.5)
    return beta, sigma, int(mask.sum())


def remap(raw, fallback, metadata):
    value = metadata.get(b"andes.dia.rt_calibration", b"none").decode().split()
    out = np.asarray(fallback, dtype=float).copy()
    finite = np.isfinite(raw)
    if value[0] == "linear":
        slope, intercept = map(float, value[1:])
        out[finite] = np.asarray(raw)[finite] * slope + intercept
    elif value[0] == "isotonic":
        pairs = np.asarray(value[1:], dtype=float).reshape(-1, 2)
        out[finite] = np.interp(np.asarray(raw)[finite], pairs[:, 0], pairs[:, 1])
    return out


def centres(candidates, own, sources, metadata):
    beta, sigma, nfit = ridge(own)
    own_ids = own.set_index("spec_id", verify_integrity=True)
    c = candidates.copy()
    c["rt_cal"] = np.nan
    c["source"] = "own"
    for source, nominees in [(None, own_ids)] + list(sources.items()):
        if source is None:
            mask = c.spec_id.isin(own_ids.index)
            ids = c.loc[mask, "spec_id"]
        else:
            prefix = f"xfer_{source}_"
            mask = c.spec_id.str.startswith(prefix)
            ids = c.loc[mask, "spec_id"].str[len(prefix):]
        if not mask.any():
            continue
        n = nominees.reindex(ids)
        if n.pred_rt.isna().any():
            raise ValueError(f"Unknown nominee ids in source {source}")
        pred = n.pred_rt.to_numpy()
        if source is not None:
            pred = remap(n.raw_pred_rt.to_numpy(), pred, metadata)
            c.loc[mask, "source"] = "xfer"
        cal = pred if beta is None else design(n, pred) @ beta
        c.loc[mask, "rt_cal"] = cal
    if c.rt_cal.isna().any():
        raise ValueError(f"Unmapped RT centres: {int(c.rt_cal.isna().sum())}")
    error = np.abs(np.abs(c.p2_rtstar - c.rt_cal) - c.p2_rterr)
    bad = error > ROUNDING_TOL_MIN
    print(f"  replay fit n={nfit}, sigma={sigma:.4f} min; centre validation max={error.max():.3g} min, "
          f"outside rounding tolerance={int(bad.sum())}/{len(c)}", flush=True)
    if bad.any():
        raise ValueError("Calibrated centre replay does not match stored p2_rterr")
    return c


def joint_apices(candidates, half):
    """Replay the joint argmax on dense saved cycle grids, rejecting grids with gaps.

    Quantity-window endpoints and presence-selected apexes carry actual scan RTs.
    Their union reconstructs a window's cycle grid. Exclude incomplete grids and
    rows without a quantity-window identity instead of inventing scan positions.
    This does not re-extract traces or recompute any likelihood.
    """
    result = pd.Series(np.nan, index=candidates.index, dtype=float)
    for _, group in candidates.groupby("quant_window", dropna=True):
        times = group[["p2_rtstar", "quant_rt_lo", "quant_rt_hi"]].to_numpy().ravel()
        grid = np.unique(times[np.isfinite(times)])
        if len(grid) < 2:
            continue
        spacing = np.diff(grid)
        cycle = np.median(spacing)
        if cycle <= 0:
            continue
        gaps = np.concatenate(([0], np.cumsum(spacing > 1.5 * cycle)))
        first = np.searchsorted(grid, group.rt_cal.to_numpy())
        selected = np.searchsorted(grid, group.p2_rtstar.to_numpy())
        offset = group.dia_jf_t_off.to_numpy()
        if not np.all(np.isfinite(offset)) or not np.all(offset == np.rint(offset)):
            raise ValueError("Joint-model offsets must be finite integer cycles")
        joint = first + offset.astype(int)
        valid = ((first > 0) & (first < len(grid)) & (joint >= 0) & (joint < len(grid))
                 & (np.abs(selected - first) <= half))
        lo = np.minimum(first - 1, joint).clip(0, len(grid) - 1)
        hi = np.maximum(first, joint).clip(0, len(grid) - 1)
        valid &= gaps[hi] == gaps[lo]
        result.loc[group.index[valid]] = grid[joint[valid]]
    return result


def main():
    qdir, fin, rep = sys.argv[1:4]
    half = int(sys.argv[4]) if len(sys.argv) > 4 else 36
    paths = sorted(glob.glob(os.path.join(qdir, "dia_pass2", "nominees", "*.parquet")))
    nominees, metadata = {}, {}
    cols = ["spec_id", "decoy", "peptide", "charge", "seq", "pred_rt", "raw_pred_rt", "rt_missing", "apex_rt", "dia_llr"]
    for path in paths:
        run = os.path.basename(path)[:-8]
        nominees[run] = pq.read_table(path, columns=cols).to_pandas()
        metadata[run] = pq.ParquetFile(path).metadata.metadata or {}
    a = pq.read_table(fin, columns=["filename", "peptide", "charge"]).to_pandas()
    a["key"] = key_of_andes(a)
    d = pq.read_table(rep, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge", "RT"]).to_pandas()
    d = d[d["Q.Value"] <= 0.01].copy()
    d["key"] = d["Stripped.Sequence"] + "/" + d["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/" + d["Precursor.Charge"].astype(str)
    rows = []
    for run, own in nominees.items():
        print(run, flush=True)
        path = os.path.join(qdir, "dia_pass2", "xfer", f"{run}.parquet")
        c = pq.read_table(path, columns=["spec_id", "decoy", "peptide", "charge", "p2_rtstar", "p2_rterr", "p2_llr", "p2_gap", "dia_jf_t_off", "quant_window", "quant_rt_lo", "quant_rt_hi"]).to_pandas()
        sources = {s: n.set_index("spec_id", verify_integrity=True) for s, n in nominees.items() if s != run}
        c = centres(c, own, sources, metadata[run])
        c["joint_rt"] = joint_apices(c, half)
        print(f"  joint argmax reconstructed on dense saved cycle grids: {c.joint_rt.notna().sum()}/{len(c)} rows", flush=True)
        del sources
        c = c[~c.decoy].copy()
        c["key"] = key_of_andes(c)
        c = c.sort_values(["source", "p2_llr"], ascending=[True, False]).drop_duplicates("key").set_index("key")
        w = c.quant_rt_hi - c.quant_rt_lo
        cycle = float(w[w > 0].median()) / (2 * QUANT_HALF_CYCLES)
        j = d[d.Run == run].drop_duplicates("key").set_index("key").join(c, how="inner")
        j["reported"] = j.index.isin(a.loc[a.filename == run, "key"])
        delta = j.p2_rtstar - j.rt_cal
        err = j.RT - j.rt_cal
        j["class"] = np.where((j.p2_rtstar - j.RT).abs() <= 2 * cycle, "same",
                               np.where(err.abs() > half * cycle, "outside_approx", "inside"))
        j["joint_same"] = (j.joint_rt - j.RT).abs() <= 2 * cycle
        j["joint_eligible"] = j.joint_rt.notna()
        j["picked_cycles"] = delta / cycle
        j["reference_nearer"] = err.abs() < delta.abs()
        j["earlier"] = delta < 0
        j["ref_error"] = err
        j["run"] = run
        rows.append(j)
    all_rows = pd.concat(rows)
    print("\nReference RT class by reported outcome, reconstructed centres; approximate span bounds")
    print(pd.crosstab(all_rows.reported, all_rows["class"]).to_string())
    print(pd.crosstab(all_rows.reported, all_rows["class"], normalize="index").round(4).to_string())
    for outcome, sub in all_rows.groupby("reported"):
        print(f"\nreported={outcome}")
        eligible = sub[sub.joint_eligible]
        print(f"  joint replay eligible={len(eligible)}/{len(sub)} reference rows")
        print(pd.crosstab(eligible["class"] == "same", eligible.joint_same).to_string())
        for name, g in sub.groupby("class"):
            err = g.ref_error
            sd = MAD_TO_SD * (err - err.median()).abs().median()
            print(f"  {name}: n={len(g)}, picked earlier than centre={g.earlier.mean():.3f}, "
                  f"reference nearer centre={g.reference_nearer.mean():.3f}, reference RT MAD-SD={sd:.3f} min, "
                  f"median selected offset={g.picked_cycles.median():+.2f} cycles, "
                  f"distant equal-LLR competitor={(g.p2_gap == 0).mean():.3f}")


if __name__ == "__main__":
    main()
