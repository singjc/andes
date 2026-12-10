"""Which stage moves the quantities of precursors whose pass-2 apex did not move.

Usage: span_stages.py CONTROL_DIR ARM_DIR STUDY SEED

Same inputs and matched set as span_moves.py. For the precursors with no apex move (p2_rtstar
within MOVE_MIN min in every matched row), the A/B ratio error per species is recomputed in each
arm from four quantities: the pass-2 row quantity `quant_frag` (search, before the study), the
final raw `quantity_frag` and `quantity` (finalize: study-chosen ions, re-centred window) and the
stable0.5-normalised `quantity_normalized`. The pass-2 and raw ratios are median-centred on the
human precursors so that run loading cancels. The stage where the arms first differ is where the
change comes from. It also reports the share of matched rows whose pass-2 `quant_frag` and
per-ion background are identical in both arms.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ion_arms import EXPECTED, species  # noqa: E402
from span_moves import KEY, MOVE_MIN  # noqa: E402

P2 = ["run", "decoy", "peptide", "charge", "p2_rtstar", "p2_ok", "quant_frag", "quant_ion_background", "quant_window"]


def pass2(d):
    parts = []
    qdir = os.path.join(d, "q", "dia_pass2")
    for f in sorted(x for x in os.listdir(qdir) if x.endswith(".parquet")):
        t = pq.read_table(os.path.join(qdir, f), columns=P2).to_pandas()
        t = t[~t.decoy & (t.p2_ok > 0)].drop_duplicates(KEY)
        t["filename"] = f[:-len(".parquet")]
        t["bg_sum"] = t.quant_ion_background.map(lambda v: float(np.nansum(v)) if v is not None else np.nan)
        parts.append(t[["filename"] + KEY + ["p2_rtstar", "quant_frag", "bg_sum"]])
    return pd.concat(parts)


def ratio_err(rows, col, sp, centre):
    w = rows.pivot_table(index=KEY, columns="filename", values=col, aggfunc="first")
    a = [r for r in w.columns if "_A_" in r]
    b = [r for r in w.columns if "_B_" in r]
    lw = np.log2(w.where(w > 0))
    lr = lw[a].mean(axis=1) - lw[b].mean(axis=1)
    s = sp.reindex(lr.index)
    if centre:
        lr = lr - lr[s == "HUMAN"].median()
    out = {}
    for k, e in EXPECTED.items():
        v = lr[s == k].dropna()
        out[k] = {"n": int(len(v)), "err": round(float((v - e).abs().median()), 4), "ratio": round(float(v.median()), 3)}
    return out


def main():
    cdir, adir, study, seed = sys.argv[1:5]
    fin = lambda d: pq.read_table(os.path.join(d, f"fin_s{seed}", "rt", "stable0.5.dia_quant.parquet")).to_pandas()
    c, a = fin(cdir), fin(adir)
    rows = c.merge(a, on=["filename"] + KEY, suffixes=("_c", "_a"))
    rows = rows[(rows.quantity_normalized_c > 0) & (rows.quantity_normalized_a > 0)]
    rows = rows.merge(pass2(cdir), on=["filename"] + KEY, how="left").merge(
        pass2(adir), on=["filename"] + KEY, how="left", suffixes=("_pc", "_pa"))
    moved = (rows.p2_rtstar_pc - rows.p2_rtstar_pa).abs() > MOVE_MIN
    mk = set(map(tuple, rows.loc[moved, KEY].values))
    rows = rows[[tuple(k) not in mk for k in rows[KEY].values]]
    sp = rows.drop_duplicates(KEY).set_index(KEY).proteins_c.map(species)
    same_q = (rows.quant_frag_pc == rows.quant_frag_pa) | (rows.quant_frag_pc.isna() & rows.quant_frag_pa.isna())
    same_bg = (rows.bg_sum_pc - rows.bg_sum_pa).abs() <= 1e-6 * rows.bg_sum_pc.abs().clip(lower=1)
    out = {"study": study, "seed": seed, "rows_unmoved": int(len(rows)),
           "same_pass2_quant": round(float(same_q.mean()), 4), "same_pass2_background": round(float(same_bg.mean()), 4),
           "same_pass2_quant_by_species": {}, "stages": {}}
    rs = rows.set_index(KEY).index.map(lambda k: sp.get(k))
    for k in EXPECTED:
        m = np.asarray(rs == k)
        out["same_pass2_quant_by_species"][k] = round(float(same_q[m].mean()), 4) if m.any() else None
    for stage, (cc, ac, centre) in {"pass2_quant_frag": ("quant_frag_pc", "quant_frag_pa", True),
                                     "final_quantity_frag": ("quantity_frag_c", "quantity_frag_a", True),
                                     "final_quantity": ("quantity_c", "quantity_a", True),
                                     "final_normalized": ("quantity_normalized_c", "quantity_normalized_a", False)}.items():
        out["stages"][stage] = {"control": ratio_err(rows, cc, sp, centre), "arm": ratio_err(rows, ac, sp, centre)}
    print(json.dumps(out))


if __name__ == "__main__":
    main()
