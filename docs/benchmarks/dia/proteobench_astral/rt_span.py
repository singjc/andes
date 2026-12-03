"""Compare the traced RT span with the run's own calibrated RT residuals.

Usage: rt_span.py QUANT_DIR DIANN_REPORT [HALF_CYCLES]

For each run, refit the pass-2 RT ridge on the saved own nominees
(peak_centres.ridge), then report quantiles of the absolute residual of the
confident targets used by the fit, and of the DIA-NN 1 % RT around the
calibrated centre of each own target nominee with the same key. The cycle
duration is inferred from the saved quantity windows (peak_centres). The span
half-width is HALF_CYCLES (36) times that duration. Coverage by the span is
the share of DIA-NN references within it. This tests whether a span set from
the confident residual tail would cover the references, without fitting
anything to DIA-NN.
"""
import glob
import json
import os
import sys

import numpy as np
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes  # noqa: E402
from peak_centres import QUANT_HALF_CYCLES, design, ridge  # noqa: E402

QUANTILES = [0.5, 0.9, 0.95, 0.99, 0.999]


def quantiles(v):
    return {str(q): float(np.quantile(v, q)) for q in QUANTILES} if len(v) else {}


def main():
    qdir, rep = sys.argv[1:3]
    half = int(sys.argv[3]) if len(sys.argv) > 3 else 36
    d = pq.read_table(rep, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence",
                                     "Precursor.Charge", "RT"]).to_pandas()
    d = d[d["Q.Value"] <= 0.01].copy()
    d["key"] = (d["Stripped.Sequence"] + "/" + d["Modified.Sequence"].str.count("UniMod:35").astype(str)
                + "/" + d["Precursor.Charge"].astype(str))
    cols = ["spec_id", "decoy", "peptide", "charge", "seq", "pred_rt", "raw_pred_rt", "rt_missing", "apex_rt", "dia_llr"]
    for path in sorted(glob.glob(os.path.join(qdir, "dia_pass2", "nominees", "*.parquet"))):
        run = os.path.basename(path)[:-len(".parquet")]
        own = pq.read_table(path, columns=cols).to_pandas()
        beta, sigma, nfit = ridge(own)
        if beta is None:
            print(run, json.dumps({"fit": "none", "n": nfit}))
            continue
        own["rt_cal"] = design(own) @ beta
        fit = ~own.decoy & (own.dia_llr > 15) & ~own.rt_missing & np.isfinite(own.pred_rt)
        res = np.abs(own.loc[fit, "apex_rt"] - own.loc[fit, "rt_cal"]).to_numpy()
        p2 = pq.read_table(os.path.join(qdir, "dia_pass2", f"{run}.parquet"),
                           columns=["quant_rt_lo", "quant_rt_hi"]).to_pandas()
        w = (p2.quant_rt_hi - p2.quant_rt_lo).to_numpy()
        cycle = float(np.median(w[w > 0])) / (2 * QUANT_HALF_CYCLES)
        t = own[~own.decoy & np.isfinite(own.rt_cal)].copy()
        t["key"] = key_of_andes(t)
        ref = d[d.Run == run].drop_duplicates("key").set_index("key").RT
        t = t[t.key.isin(ref.index)]
        err = (ref.reindex(t.key).to_numpy() - t.rt_cal.to_numpy())
        best = {}
        for k, e in zip(t.key, np.abs(err)):
            best[k] = min(best.get(k, np.inf), e)
        ref_err = np.array(list(best.values()))
        span = half * cycle
        print(run, json.dumps({
            "fit_n": nfit, "sigma_min": sigma, "cycle_min": cycle, "span_half_min": span,
            "confident_abs_residual_min": quantiles(res),
            "confident_outside_span": float((res > span).mean()),
            "reference_keys": len(ref_err),
            "reference_abs_error_min": quantiles(ref_err),
            "reference_outside_span": float((ref_err > span).mean()),
        }), flush=True)


if __name__ == "__main__":
    main()
