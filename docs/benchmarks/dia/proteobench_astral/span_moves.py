"""Where the wider traced span changes DI15 quantities: apex moves against unchanged apexes.

Usage: span_moves.py CONTROL_DIR ARM_DIR STUDY SEED

CONTROL_DIR and ARM_DIR are study run directories (pk_<arm>_<study>) with q/dia_pass2/*.parquet
and fin_s<SEED>/rt/stable0.5.dia_quant.parquet. On the rows reported with a positive quantity in
both arms, each precursor's log2 A/B ratio error (|ratio - expected|, ion_arms.EXPECTED) is
computed in each arm. Precursors are split by whether any of their rows changed its pass-2 apex
(p2_rtstar differs by more than MOVE_MIN minutes), and by where the moved apexes went: beyond the
control's traced span (|arm p2_rterr| above the control's largest |p2_rterr| of the run) or
inside it, and in which condition. Per species and group it reports the precursor count, the
median error in each arm and the median signed ratio (compression shows as a ratio nearer 0).
Expected ratios are design values, not identity truth.
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ion_arms import EXPECTED, species  # noqa: E402

MOVE_MIN = 0.03
KEY = ["peptide", "charge"]


def apexes(d):
    parts = []
    for f in sorted(glob.glob(os.path.join(d, "q", "dia_pass2", "*.parquet"))):
        t = pq.read_table(f, columns=["run", "decoy", "peptide", "charge", "p2_rtstar", "p2_rterr", "p2_ok"]).to_pandas()
        t = t[~t.decoy & (t.p2_ok > 0)]
        t["filename"] = os.path.basename(f)[:-len(".parquet")]
        parts.append(t.drop_duplicates(["filename"] + KEY))
    return pd.concat(parts)[["filename"] + KEY + ["p2_rtstar", "p2_rterr"]]


def ratios(d, keys):
    w = d.pivot_table(index=KEY, columns="filename", values="quantity_normalized", aggfunc="first").reindex(keys)
    runs = list(w.columns)
    a = [r for r in runs if "_A_" in r]
    b = [r for r in runs if "_B_" in r]
    lw = np.log2(w.where(w > 0))
    return lw[a].mean(axis=1) - lw[b].mean(axis=1)


def main():
    cdir, adir, study, seed = sys.argv[1:5]
    fin = lambda d: pq.read_table(os.path.join(d, f"fin_s{seed}", "rt", "stable0.5.dia_quant.parquet")).to_pandas()
    c, a = fin(cdir), fin(adir)
    rows = c.merge(a, on=["filename"] + KEY, suffixes=("_c", "_a"))
    rows = rows[(rows.quantity_normalized_c > 0) & (rows.quantity_normalized_a > 0)]
    w = rows.pivot_table(index=KEY, columns="filename", values="quantity_normalized_c", aggfunc="first")
    an = [r for r in w.columns if "_A_" in r]
    bn = [r for r in w.columns if "_B_" in r]
    ok = (w.notna().sum(axis=1) >= 3) & w[an].notna().any(axis=1) & w[bn].notna().any(axis=1)
    keys = w.index[ok]
    rows = rows.set_index(KEY).loc[keys].reset_index()
    cc = rows.rename(columns={"quantity_normalized_c": "quantity_normalized"})
    aa = rows.rename(columns={"quantity_normalized_a": "quantity_normalized"})
    lr_c, lr_a = ratios(cc, keys), ratios(aa, keys)
    sp = rows.drop_duplicates(KEY).set_index(KEY).proteins_c.map(species).reindex(keys)
    ac, aa_ = apexes(cdir), apexes(adir)
    span = ac.assign(e=ac.p2_rterr.abs()).groupby("filename").e.max()
    m = rows[["filename"] + KEY].merge(ac, on=["filename"] + KEY, how="left").merge(
        aa_, on=["filename"] + KEY, how="left", suffixes=("_c", "_a"))
    m["moved"] = (m.p2_rtstar_c - m.p2_rtstar_a).abs() > MOVE_MIN
    m["beyond"] = m.moved & (m.p2_rterr_a.abs() > m.filename.map(span))
    m["cond"] = np.where(m.filename.str.contains("_A_"), "A", "B")
    g = m.groupby(KEY)
    per = pd.DataFrame({
        "moved": g.moved.any(), "beyond": g.beyond.any(),
        "moved_A": g.apply(lambda x: bool((x.moved & (x.cond == "A")).any())),
        "moved_B": g.apply(lambda x: bool((x.moved & (x.cond == "B")).any())),
    }).reindex(keys)
    per["species"] = sp
    per["lr_c"], per["lr_a"] = lr_c, lr_a
    per["exp"] = per.species.map(EXPECTED)
    per["err_c"] = (per.lr_c - per.exp).abs()
    per["err_a"] = (per.lr_a - per.exp).abs()
    per = per.dropna(subset=["species", "err_c", "err_a"])
    out = {"study": study, "seed": seed, "spans_min": {k: round(float(v), 3) for k, v in span.items()},
           "rows_matched": int(len(rows)), "groups": {}}
    for s in EXPECTED:
        t = per[per.species == s]
        if not len(t):
            continue
        grp = {"all": t, "unmoved": t[~t.moved], "moved_inside": t[t.moved & ~t.beyond], "moved_beyond": t[t.beyond],
               "moved_in_A": t[t.moved_A & ~t.moved_B], "moved_in_B": t[t.moved_B & ~t.moved_A], "moved_in_both": t[t.moved_A & t.moved_B]}
        out["groups"][s] = {k: {"n": int(len(v)), "err_c": round(float(v.err_c.median()), 4) if len(v) else None,
                                "err_a": round(float(v.err_a.median()), 4) if len(v) else None,
                                "ratio_c": round(float(v.lr_c.median()), 3) if len(v) else None,
                                "ratio_a": round(float(v.lr_a.median()), 3) if len(v) else None,
                                "worse": int((v.err_a > v.err_c + 0.05).sum()), "better": int((v.err_a < v.err_c - 0.05).sum())}
                            for k, v in grp.items()}
    print(json.dumps(out))


if __name__ == "__main__":
    main()
