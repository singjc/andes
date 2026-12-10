"""Does the window-mixture own share move the quantities of precursors whose apex did not move?

Usage: span_mix.py CONTROL_DIR ARM_DIR STUDY SEED

Same matched, unmoved set as span_stages.py. Per arm, the study fragment quantity is recomputed
from the pass-2 per-ion areas, co-elution correlations and mixture own shares (`quant_ion_own`)
of the matched rows, following dia::study::study_fragment_quantities without the
reported-set shared-ion ordering: ions ranked by median correlation, the first 8 summed, each
scaled by its median own share (NaN as 1, clamped to 0..1), or not scaled. If the arms differ
with scaling and agree without it, the mixture own shares carry the change. Also reports how
many matched rows have a different own-share vector, and the median own share of the summed
ions by species and condition in each arm.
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
from span_stages import ratio_err  # noqa: E402

IONS = 8
P2 = ["decoy", "peptide", "charge", "p2_rtstar", "p2_ok", "quant_ion_area", "quant_ion_corr", "quant_ion_own"]


def pass2(d):
    parts = []
    qdir = os.path.join(d, "q", "dia_pass2")
    for f in sorted(x for x in os.listdir(qdir) if x.endswith(".parquet")):
        t = pq.read_table(os.path.join(qdir, f), columns=P2).to_pandas()
        t = t[~t.decoy & (t.p2_ok > 0)].drop_duplicates(KEY)
        t["filename"] = f[:-len(".parquet")]
        parts.append(t[["filename"] + KEY + P2[3:4] + P2[5:]])
    return pd.concat(parts)


def study_q(rows, sfx, scaled):
    out = pd.Series(np.nan, index=rows.index)
    own_used = pd.Series(np.nan, index=rows.index)
    for _, g in rows.groupby(KEY):
        area = [np.asarray(v, float) if v is not None else np.array([]) for v in g[f"quant_ion_area{sfx}"]]
        corr = [np.asarray(v, float) if v is not None else np.array([]) for v in g[f"quant_ion_corr{sfx}"]]
        own = [np.asarray(v, float) if v is not None else np.array([]) for v in g[f"quant_ion_own{sfx}"]]
        n = max((len(a) for a in area), default=0)
        if n == 0:
            continue
        rank = []
        scale = []
        for j in range(n):
            c = [x[j] for x in corr if j < len(x) and np.isfinite(x[j])]
            rank.append(np.median(c) if c else -np.inf)
            s = [(x[j] if np.isfinite(x[j]) else 1.0) for x in own if j < len(x)]
            scale.append(float(np.clip(np.median(s), 0, 1)) if s else 1.0)
        ions = sorted(range(n), key=lambda j: (rank[j] == -np.inf, -rank[j], j))[:IONS]
        for idx, a in zip(g.index, area):
            tot = sum(a[j] * (scale[j] if scaled else 1.0) for j in ions if j < len(a) and a[j] > 0 and np.isfinite(a[j]))
            out[idx] = tot if tot > 0 else np.nan
            own_used[idx] = float(np.mean([scale[j] for j in ions]))
    return out, own_used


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
    rows = rows[[tuple(k) not in mk for k in rows[KEY].values]].reset_index(drop=True)
    sp = rows.drop_duplicates(KEY).set_index(KEY).proteins_c.map(species)

    def same(x, y):
        if x is None or y is None:
            return x is None and y is None
        x, y = np.asarray(x, float), np.asarray(y, float)
        return len(x) == len(y) and bool(np.all((x == y) | (np.isnan(x) & np.isnan(y))))
    same_own = np.array([same(x, y) for x, y in zip(rows.quant_ion_own_pc, rows.quant_ion_own_pa)])
    same_area = np.array([same(x, y) for x, y in zip(rows.quant_ion_area_pc, rows.quant_ion_area_pa)])
    out = {"study": study, "seed": seed, "rows_unmoved": int(len(rows)),
           "same_own_vector": round(float(same_own.mean()), 4), "same_area_vector": round(float(same_area.mean()), 4),
           "stages": {}, "own_used": {}}
    for scaled in (True, False):
        qc, oc = study_q(rows, "_pc", scaled)
        qa, oa = study_q(rows, "_pa", scaled)
        rows["q_c"], rows["q_a"] = qc, qa
        name = "scaled_by_mixture_own" if scaled else "not_scaled"
        out["stages"][name] = {"control": ratio_err(rows, "q_c", sp, True), "arm": ratio_err(rows, "q_a", sp, True)}
        if scaled:
            rs = rows.set_index(KEY).index.map(lambda k: sp.get(k))
            cond = np.where(rows.filename.str.contains("_A_"), "A", "B")
            for s in EXPECTED:
                for cd in ("A", "B"):
                    m = np.asarray(rs == s) & (cond == cd)
                    out["own_used"][f"{s}_{cd}"] = [round(float(np.nanmedian(oc[m])), 4), round(float(np.nanmedian(oa[m])), 4),
                                                    round(float(np.nanmean(oc[m])), 4), round(float(np.nanmean(oa[m])), 4)]
    print(json.dumps(out))


if __name__ == "__main__":
    main()
