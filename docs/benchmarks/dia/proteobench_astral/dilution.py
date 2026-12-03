"""dilution.py <andes dia_quant.parquet> [<diann report.parquet>] [name=<dia_quant.parquet> ...]:
accuracy of the log2 ratio to the
100 % point along a matrix-matched calibration curve (Pino et al. 2020, J. Proteome Res. 19:1147),
here PXD042704 (Heil et al. 2023, J. Proteome Res. 22:3290): light HeLa diluted into SILAC-heavy
HeLa at a constant total load, points A-I = 0, 0.5, 1, 5, 10, 25, 50, 70, 100 % x 3 injections.

Every quantified peptide is diluted, so no run normalisation is applied: the quantities are the
unnormalised ones (andes `quantity`, `quantity_frag`, `quantity_ms1`; DIA-NN Precursor.Quantity).
For a precursor at a point c with at least 2 of 3 runs, and at least 2 of 3 runs at 100 %,
e = mean log2 at c - mean log2 at 100 % - log2(c / 100). Per point: precursors, median e and
median |e|. A positive median e is compression: the low point is over-quantified against the
expected ratio (interference, a noise floor or carryover).
At 0 % the expected light signal is none: the share of 100 % precursors still quantified in at
least 2 of 3 blank runs, and their median log2 level against 100 %.
Arms: andes quantity, fragment, MS1 and fragment^(1-w) x MS1^w for w in WEIGHTS, and the `quantity`
of each name=path table (e.g. ms1_strat.py output); with a DIA-NN report, each arm is also scored
on the precursors both tools quantify at that point.
"""
import os
import re
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes  # noqa: E402

LEVELS = dict(zip("ABCDEFGHI", (0.0, 0.5, 1.0, 5.0, 10.0, 25.0, 50.0, 70.0, 100.0)))
WEIGHTS = (0.25, 0.5)
MIN_RUNS = 2


def point_of(name):
    m = re.search(r"_([A-I])_(\d)(?:\.\w+)?$", str(name))
    return LEVELS[m.group(1)] if m else np.nan


def andes_arms(path):
    a = pq.read_table(path).to_pandas()
    a["key"] = key_of_andes(a)
    arms = {"quantity": a.quantity, "frag": a.quantity_frag, "ms1": a.quantity_ms1}
    both = (a.quantity_frag > 0) & (a.quantity_ms1 > 0)
    for w in WEIGHTS:
        arms[f"mix{w}"] = (a.quantity_frag ** (1 - w) * a.quantity_ms1 ** w).where(both, a.quantity_frag)
    return {k: pd.DataFrame({"key": a.key, "filename": a.filename, "q": v}) for k, v in arms.items()}


def diann(path):
    d = pq.read_table(path, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence",
                                     "Precursor.Charge", "Precursor.Quantity"]).to_pandas()
    d = d[d["Q.Value"] <= 0.01]
    key = (d["Stripped.Sequence"] + "/" + d["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/"
           + d["Precursor.Charge"].astype(str))
    return pd.DataFrame({"key": key, "filename": d.Run.astype(str), "q": d["Precursor.Quantity"]})


def by_point(t):
    """Per precursor and point (precursor x point frames): mean log2 quantity, runs, mean linear
    quantity and the standard deviation of log2 over the runs."""
    t = t[t.q > 0].assign(point=t.filename.map(point_of), l=np.log2(t.q[t.q > 0]))
    g = t.groupby(["key", "point"])
    return g.l.mean().unstack(), g.l.count().unstack(), g.q.mean().unstack(), g.l.std().unstack()


def errors(t):
    """Per point c: `e` (log2 ratio to 100 % minus expected), `bs` (the same after the blank's mean
    linear quantity is subtracted at c and at 100 %, when the blank has at least MIN_RUNS runs;
    precursors whose subtracted value is not positive are left out) and `sd` (the replicate SD
    of log2 at c, for precursors with all 3 runs). Also the blank summary."""
    mean, n, lin, sd = by_point(t)
    n = n.fillna(0)
    ok100 = n.get(100.0, pd.Series(0, index=n.index)).fillna(0) >= MIN_RUNS
    b0 = lin[0.0].where(n[0.0] >= MIN_RUNS).fillna(0.0) if 0.0 in lin else pd.Series(0.0, index=lin.index)
    out = {"e": {}, "bs": {}, "sd": {}}
    for c in sorted(LEVELS.values()):
        if c in (0.0, 100.0) or c not in mean:
            continue
        ok = ok100 & (n[c] >= MIN_RUNS)
        out["e"][c] = (mean[c] - mean[100.0] - np.log2(c / 100.0))[ok]
        num, den = lin[c] - b0, lin[100.0] - b0
        okb = ok & (num > 0) & (den > 0)
        out["bs"][c] = (np.log2(num[okb] / den[okb]) - np.log2(c / 100.0))
        out["sd"][c] = sd[c][n[c] >= 3].dropna()
    blank = None
    if 0.0 in mean:
        okb = ok100 & (n[0.0] >= MIN_RUNS)
        blank = (int(ok100.sum()), int(okb.sum()), float((mean[0.0] - mean[100.0])[okb].median()) if okb.any() else np.nan)
    return out, blank


def show(name, e, keep=None, signed=True):
    parts = []
    for c, x in e.items():
        if keep is not None:
            x = x[x.index.isin(keep.get(c, ()))]
        if signed:
            parts.append(f"{c:g}%: n {len(x)} e {x.median():+.3f} |e| {x.abs().median():.3f}")
        else:
            parts.append(f"{c:g}%: n {len(x)} {x.median():.3f}")
    print(f"{name:12s} " + " | ".join(parts))


def show_blank(name, blank):
    if blank is not None:
        print(f"{name:12s} blank: {blank[1]} of {blank[0]} precursors ({blank[1] / max(blank[0], 1):.1%}) "
              f"quantified in >= {MIN_RUNS} of 3 blank runs, median log2 vs 100 % {blank[2]:+.2f}")


SECTIONS = (("e", "log2 ratio to 100 % minus expected", True),
            ("bs", "the same after subtracting the blank's mean quantity", True),
            ("sd", "replicate SD of log2 at the point (3 runs)", False))


def main():
    args = sys.argv[1:]
    extra = [a.split("=", 1) for a in args[1:] if "=" in a]
    diann_path = next((a for a in args[1:] if "=" not in a), None)
    arms = andes_arms(args[0])
    for name, path in extra:
        arms[name] = andes_arms(path)["quantity"]
    res = {k: errors(v) for k, v in arms.items()}
    if diann_path:
        res["DIA-NN"] = errors(diann(diann_path))
    for k, (_, b) in res.items():
        show_blank(k, b)
    for sec, what, signed in SECTIONS:
        print(f"######## own precursors per point: {what}")
        for k, (m, _) in res.items():
            show(k, m[sec], signed=signed)
    if diann_path:
        a, d = res["quantity"][0], res["DIA-NN"][0]
        for sec, what, signed in SECTIONS:
            keep = {c: set(a[sec][c].index) & set(d[sec][c].index) for c in d[sec] if c in a[sec]}
            print(f"######## shared precursors per point (andes quantity and DIA-NN both): {what}")
            for k, (m, _) in res.items():
                show(k, m[sec], keep, signed)


if __name__ == "__main__":
    main()
