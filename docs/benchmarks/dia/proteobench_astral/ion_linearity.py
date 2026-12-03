"""ion_linearity.py <quant_dir> <dia_quant.parquet> <diann report.parquet>: is the per-ion response
along the matrix-matched calibration curve of dilution.py (PXD042704) linear at the top of the
intensity range (detector saturation) and after background subtraction?

Uses ion_dilution.py's join and per-ion error e = mean log2 area at c - mean log2 area at 100 % -
log2(c/100), over the six summed ions of the precursors that DIA-NN also quantifies at c. Prints:

  level      median e by decile of the ion's mean log2 area at 100 %, and the same for the ion's
             e less the mean e of its precursor's other ions (`within`), which removes what
             the ions of a precursor share (interference on the precursor, its noise floor)
  bg share   median e by the ion's background share at 100 % (window cycles x background per
             cycle over the area plus that), for the subtracted area and for the area with its
             background added back (`raw`)
  top        for precursors whose most intense ion is in the top level decile: median e of
             that ion and of the precursor's other ions, and the precursor's error under the
             sum of the six ions (base) and the sum without the most intense ion (drop1)
"""
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dilution as dl  # noqa: E402
from ion_arms import WINDOW_CYCLES  # noqa: E402
from ion_dilution import POINTS, TOP, load, long_ions  # noqa: E402


def per_ion(ions, value):
    t = ions[ions.ion < TOP].assign(v=value)
    t = t[t.v > 0].assign(l=lambda x: np.log2(x.v))
    g = t.groupby(["key", "ion", "point"]).l
    return g.mean().unstack(), g.count().unstack()


def cells(e, by):
    s = e.groupby(by, observed=True).agg(["count", "median"])
    return "  ".join(f"{k}: {r['median']:+.3f}" for k, r in s.iterrows() if r["count"] >= 200)


def main():
    qdir, src, dn_path = sys.argv[1:4]
    rep = pq.read_table(src).to_pandas()
    ions = long_ions(load(qdir, rep))
    dn, _ = dl.errors(dl.diann(dn_path))
    bgw = WINDOW_CYCLES * ions.background.fillna(0.0)
    mean, n = per_ion(ions, ions.area)
    rmean, rn = per_ion(ions, ions.area.where(ions.area > 0, 0.0) + bgw)
    t100 = ions[(ions.ion < TOP) & (ions.point == 100.0) & (ions.area > 0)]
    share = (bgw[t100.index] / (t100.area + bgw[t100.index])).groupby([t100.key, t100.ion]).median()
    for c in POINTS:
        ok = (n[c] >= dl.MIN_RUNS) & (n[100.0] >= dl.MIN_RUNS)
        e = (mean[c] - mean[100.0] - np.log2(c / 100.0))[ok]
        e = e[e.index.get_level_values("key").isin(set(dn["e"][c].index))]
        lvl = mean[100.0].reindex(e.index)
        dec = pd.qcut(lvl, 10, labels=False) + 1
        keys = e.index.get_level_values("key")
        tot, cnt = e.groupby(keys).transform("sum"), e.groupby(keys).transform("count")
        within = (e - (tot - e) / (cnt - 1)).where(cnt > 1)
        print(f"\n{c:g} %: {len(e)} ions of {keys.nunique()} shared precursors, median e {e.median():+.3f}")
        print(f"  level decile        {cells(e, dec)}")
        print(f"  level decile within {cells(within, dec)}")
        print("  decile edges (log2 area at 100 %): " + " ".join(f"{q:.1f}" for q in np.quantile(lvl, np.linspace(0, 1, 11))))
        okr = (rn[c] >= dl.MIN_RUNS) & (rn[100.0] >= dl.MIN_RUNS)
        er = (rmean[c] - rmean[100.0] - np.log2(c / 100.0))[okr].reindex(e.index)
        sb = pd.cut(share.reindex(e.index).fillna(0.0), [-0.01, 0.0, 0.05, 0.1, 0.2, 0.35, 0.5, 1.0],
                    labels=["0", "<.05", ".05-.1", ".1-.2", ".2-.35", ".35-.5", ">.5"])
        print(f"  bg share subtracted {cells(e, sb)}")
        print(f"  bg share raw        {cells(er, sb)}")
        top_ion = lvl.groupby(keys).idxmax()
        top_dec = dec.reindex(pd.MultiIndex.from_tuples(top_ion.values, names=["key", "ion"]))
        hot = set(k for (k, _), d in zip(top_dec.index, top_dec.values) if d == 10)
        hm = keys.isin(hot)
        is_top = e.index.isin(list(top_ion.values))
        hot_ion = e[hm & is_top]
        others = e[hm & ~is_top]
        print(f"  top: {len(hot)} precursors, their most intense ion e {hot_ion.median():+.3f} |e| {hot_ion.abs().median():.3f}, "
              f"other ions e {others.median():+.3f} |e| {others.abs().median():.3f}")
        sel = ions[(ions.ion < TOP) & ions.key.isin(hot) & (ions.area > 0)]
        base = sel.groupby(["key", "filename"]).area.sum()
        topn = pd.Series([i for _, i in top_ion[top_ion.index.isin(hot)].values], index=top_ion[top_ion.index.isin(hot)].index)
        drop = sel[sel.ion.values != topn.reindex(sel.key).values].groupby(["key", "filename"]).area.sum()
        for name, s in (("base", base), ("drop1", drop)):
            s = s.reset_index()
            s.columns = ["key", "filename", "q"]
            x = dl.errors(s)[0]["e"][c]
            k = x.index.intersection(dn["e"][c].index)
            print(f"  top {name:5s} n {len(k)} e {x[k].median():+.3f} |e| {x[k].abs().median():.3f}  "
                  f"(DIA-NN e {dn['e'][c][k].median():+.3f} |e| {dn['e'][c][k].abs().median():.3f})", flush=True)


if __name__ == "__main__":
    main()
