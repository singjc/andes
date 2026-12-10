"""im_feasibility.py REPORT.parquet TDF_DIR OUT.json: how well do simple 1/K0 models predict observed ion mobility?

Feasibility check only (not a training run): the targets are DIA-NN's precursor apex 1/K0 (`IM`) at q <= 0.01 on a
benchmark run, so nothing fitted here may be shipped (docs/dev/open-data-models.md: never train on a benchmark set).
5-fold cross-validated residuals of
  M0  per charge, 1/K0 = a + b * m/z
  M1  per charge, 1/K0 = a + b * log M + c * log^2 M (M = neutral mass)
  M2  M1 + amino-acid composition counts (20 residues + Ox M), ridge, per charge
against DIA-NN's own library prediction (`Predicted.IM`), and the diaPASEF window mobility span: the median
DiaFrameMsMsWindows scan range times the acquisition 1/K0 range over the scan count (a linear approximation).
"""
import json
import sqlite3
import sys

import numpy as np
import pandas as pd

AA = "ACDEFGHIKLMNPQRSTVWY"


def design(df, kind):
    m = df.mass.values
    lm = np.log(m)
    if kind == "M0":
        return np.c_[np.ones(len(df)), df.mz.values]
    x = np.c_[np.ones(len(df)), lm, lm ** 2]
    if kind == "M1":
        return x
    comp = np.array([[s.count(a) for a in AA] for s in df.seq])
    ox = df.modseq.str.count("UniMod:35").values[:, None]
    return np.c_[x, comp / m[:, None] * 1000.0, ox]


def cv_resid(df, kind, k=5, ridge=1e-3, seed=0):
    rng = np.random.default_rng(seed)
    res = np.full(len(df), np.nan)
    for z, g in df.groupby("z"):
        if len(g) < 50:
            continue
        idx = g.index.values
        fold = rng.integers(0, k, len(idx))
        x = design(g, kind)
        y = g.im.values
        for f in range(k):
            tr, te = fold != f, fold == f
            a = x[tr]
            w = np.linalg.solve(a.T @ a + ridge * np.eye(a.shape[1]), a.T @ y[tr])
            res[idx[te]] = y[te] - x[te] @ w
    return res


def summary(r):
    r = r[np.isfinite(r)]
    a = np.abs(r)
    return {"n": int(len(r)), "sd": float(r.std()), "mad_sd": float(1.4826 * np.median(np.abs(r - np.median(r)))),
            "abs_q68": float(np.quantile(a, 0.68)), "abs_q95": float(np.quantile(a, 0.95))}


def main(rep, tdf_dir, out):
    t = pd.read_parquet(rep, columns=["Run", "Modified.Sequence", "Stripped.Sequence", "Precursor.Charge",
                                      "Precursor.Mz", "Q.Value", "IM", "Predicted.IM"])
    t = t[(t["Q.Value"] <= 0.01) & (t.IM > 0)].drop_duplicates(["Modified.Sequence", "Precursor.Charge"])
    df = pd.DataFrame({"seq": t["Stripped.Sequence"].values, "modseq": t["Modified.Sequence"].values,
                       "z": t["Precursor.Charge"].astype(int).values, "mz": t["Precursor.Mz"].values,
                       "im": t.IM.values, "pred": t["Predicted.IM"].values})
    df["mass"] = (df.mz - 1.007276) * df.z
    res = {"precursors": len(df), "by_charge": df.z.value_counts().to_dict(),
           "im_range": [float(df.im.quantile(0.01)), float(df.im.quantile(0.99))]}
    for k in ("M0", "M1", "M2"):
        res[k] = summary(cv_resid(df, k))
    res["diann_predicted_raw"] = summary(df.im.values - df.pred.values)
    lin = np.polyfit(df.pred.values, df.im.values, 1)
    res["diann_predicted_linear_recal"] = summary(df.im.values - np.polyval(lin, df.pred.values))
    con = sqlite3.connect(f"{tdf_dir}/analysis.tdf")
    w = pd.read_sql("SELECT WindowGroup, ScanNumBegin, ScanNumEnd, IsolationMz, IsolationWidth "
                    "FROM DiaFrameMsMsWindows", con)
    nscan = int(pd.read_sql("SELECT MAX(NumScans) n FROM Frames", con).n[0])
    span = (w.ScanNumEnd - w.ScanNumBegin).values
    res["windows"] = {"n": int(len(w)), "num_scans": nscan, "scan_span_median": float(np.median(span)),
                      "scan_span_range": [int(span.min()), int(span.max())]}
    props = dict(con.execute("SELECT Key, Value FROM GlobalMetadata").fetchall())
    lo, hi = float(props.get("OneOverK0AcqRangeLower", "nan")), float(props.get("OneOverK0AcqRangeUpper", "nan"))
    per_scan = (hi - lo) / nscan
    res["windows"]["k0_acq_range"] = [lo, hi]
    res["windows"]["k0_span_median"] = float(np.median(span) * per_scan)
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
