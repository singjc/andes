"""Emulate finalize's study fragment quantity to find what moves unmoved DI15 precursors.

Usage: span_shared.py CONTROL_DIR ARM_DIR STUDY SEED

Ports dia::study::shared_ions::own_shares (ions of reported precursors of a run shared within
2 x 7 ppm in the same isolation window with overlapping quantity windows, own share by expected
contribution) and dia::study::study_fragment_quantities (per precursor, ions ranked by median
co-elution correlation over its reported rows, ions whose median own share is below 0.5 last,
the first 8 summed, each scaled by its median window-mixture own share) to Python, from each
arm's reported rows (fin_s<SEED>/<study>.dia_quant.parquet) and pass-2 tables.

Checks first that the emulation reproduces each arm's quantity_frag. Then, on the matched rows
of precursors whose apex did not move, recomputes the arm's quantities with the control's
shared-ion own shares and with the control's reported rows per precursor, to see which input
carries the change in E. coli and yeast error.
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

TOL = 2 * 7.0e-6
IONS = 8
OWN_MAJORITY = 0.5
P2 = ["decoy", "peptide", "charge", "p2_rtstar", "p2_ok", "quant_ion_area", "quant_ion_corr", "quant_ion_own",
      "quant_ion_mz", "quant_ion_pred", "quant_window", "quant_rt_lo", "quant_rt_hi"]


def arr(v):
    return np.asarray(v, float) if v is not None else np.array([])


def load(d, study, seed):
    fin = pq.read_table(os.path.join(d, f"fin_s{seed}", f"{study}.dia_quant.parquet")).to_pandas()
    parts = []
    qdir = os.path.join(d, "q", "dia_pass2")
    for f in sorted(x for x in os.listdir(qdir) if x.endswith(".parquet")):
        t = pq.read_table(os.path.join(qdir, f), columns=P2).to_pandas()
        t = t[~t.decoy & (t.p2_ok > 0)].drop_duplicates(KEY)
        t["filename"] = f[:-len(".parquet")]
        parts.append(t)
    p2 = pd.concat(parts).drop(columns=["decoy", "p2_ok"])
    rep = fin.merge(p2, on=["filename"] + KEY, how="inner").reset_index(drop=True)
    for c in ["quant_ion_area", "quant_ion_corr", "quant_ion_own", "quant_ion_mz", "quant_ion_pred"]:
        rep[c] = rep[c].map(arr)
    return rep


def own_shares(run):
    """own_shares of one run's reported rows (index-aligned list of arrays)."""
    ions = []
    for r, row in enumerate(run.itertuples(index=False)):
        lo, hi = row.quant_rt_lo, row.quant_rt_hi
        if row.quant_window is None or not (np.isfinite(lo) and np.isfinite(hi)):
            continue
        for j, mz in enumerate(row.quant_ion_mz):
            if np.isfinite(mz):
                ions.append((int(row.quant_window), float(mz), r, j, float(lo), float(hi)))
    ions.sort(key=lambda x: (x[0], x[1]))
    n = len(run)
    shared = [np.zeros(len(m), bool) for m in run.quant_ion_mz]
    partners = [[] for _ in ions]
    for a in range(len(ions)):
        wa, mza, ra, ja, la, ha = ions[a]
        for b in range(a + 1, len(ions)):
            wb, mzb, rb, jb, lb, hb = ions[b]
            if wb != wa or mzb - mza > TOL * mza:
                break
            ov = min(ha, hb) - max(la, lb)
            if ov <= 0 or ra == rb:
                continue
            shared[ra][ja] = shared[rb][jb] = True
            partners[a].append((b, ov / (hb - lb)))
            partners[b].append((a, ov / (ha - la)))
    area, pred = list(run.quant_ion_area), list(run.quant_ion_pred)
    scale = np.full(n, np.nan)
    for r in range(n):
        m = ~shared[r] & (area[r] > 0) & np.isfinite(pred[r])
        a, p = area[r][m].sum(), pred[r][m].sum()
        if a > 0 and p > 0:
            scale[r] = a / p
    own = [np.ones(len(m)) for m in run.quant_ion_mz]
    for k, (_, _, r, j, _, _) in enumerate(ions):
        if not shared[r][j] or not partners[k]:
            continue
        mine = scale[r] * pred[r][j]
        theirs = sum(e for e in (scale[ions[b][2]] * pred[ions[b][2]][ions[b][3]] * f for b, f in partners[k]) if np.isfinite(e))
        own[r][j] = mine / (mine + theirs) if np.isfinite(mine) and mine + theirs > 0 else np.nan
    return own


def study_quantities(rep, own):
    q = pd.Series(np.nan, index=rep.index)
    for _, g in rep.groupby(KEY):
        idx = list(g.index)
        n = max(len(rep.at[i, "quant_ion_area"]) for i in idx)
        if n == 0:
            continue
        rank, foreign, scale = [], [], []
        for j in range(n):
            c = [rep.at[i, "quant_ion_corr"][j] for i in idx if j < len(rep.at[i, "quant_ion_corr"])]
            c = [v for v in c if np.isfinite(v)]
            rank.append(float(np.median(c)) if c else -np.inf)
            s = [own[i][j] if i in own and j < len(own[i]) else 1.0 for i in idx if j < len(rep.at[i, "quant_ion_area"])]
            s = [0.0 if not np.isfinite(v) else v for v in s]
            foreign.append(bool(s) and float(np.median(s)) < OWN_MAJORITY)
            m = [rep.at[i, "quant_ion_own"][j] if j < len(rep.at[i, "quant_ion_own"]) else 1.0
                 for i in idx if j < len(rep.at[i, "quant_ion_area"])]
            m = [1.0 if not np.isfinite(v) else v for v in m]
            scale.append(float(np.clip(np.median(m), 0, 1)) if m else 1.0)
        ions = sorted(range(n), key=lambda j: (rank[j] == -np.inf, foreign[j], -rank[j], j))[:IONS]
        for i in idx:
            a = rep.at[i, "quant_ion_area"]
            t = sum(a[j] * scale[j] for j in ions if j < len(a) and a[j] > 0 and np.isfinite(a[j] * scale[j]))
            q[i] = t if t > 0 else np.nan
    return q


def owns(rep):
    out = {}
    for _, run in rep.groupby("filename"):
        for i, o in zip(run.index, own_shares(run)):
            out[i] = o
    return out


def main():
    cdir, adir, study, seed = sys.argv[1:5]
    c, a = load(cdir, study, seed), load(adir, study, seed)
    oc, oa = owns(c), owns(a)
    c["emu"], a["emu"] = study_quantities(c, oc), study_quantities(a, oa)
    out = {"study": study, "seed": seed, "reported": [len(c), len(a)]}
    for name, t in (("control", c), ("arm", a)):
        m = t.quantity_frag.notna() & t.emu.notna()
        out[f"emulation_{name}"] = {"rows": int(m.sum()), "max_rel": float((t.emu[m] / t.quantity_frag[m] - 1).abs().max()),
                                    "share_within_1e-4": float(((t.emu[m] / t.quantity_frag[m] - 1).abs() < 1e-4).mean())}
    key = lambda t: list(zip(t.filename, t.peptide, t.charge))
    ci = dict(zip(key(c), c.index))
    own_from_c = {i: oc[ci[k]] if k in ci else oa[i] for i, k in zip(a.index, key(a))}
    a["emu_own_c"] = study_quantities(a, own_from_c)
    keep_c = set(key(c))
    a_c = a[[k in keep_c for k in key(a)]].copy()
    a_c["emu_rows_c"] = study_quantities(a_c, oa)
    a = a.merge(a_c[["filename"] + KEY + ["emu_rows_c"]], on=["filename"] + KEY, how="left")
    rows = c.merge(a, on=["filename"] + KEY, suffixes=("_c", "_a"))
    rows = rows[(rows.quantity_frag_c > 0) & (rows.quantity_frag_a > 0)]
    moved = (rows.p2_rtstar_c - rows.p2_rtstar_a).abs() > MOVE_MIN
    mk = set(map(tuple, rows.loc[moved, KEY].values))
    rows = rows[[tuple(k) not in mk for k in rows[KEY].values]]
    w = rows.pivot_table(index=KEY, columns="filename", values="quantity_frag_c", aggfunc="first")
    an = [r for r in w.columns if "_A_" in r]
    bn = [r for r in w.columns if "_B_" in r]
    ok = (w.notna().sum(axis=1) >= 3) & w[an].notna().any(axis=1) & w[bn].notna().any(axis=1)
    rows = rows.set_index(KEY).loc[w.index[ok]].reset_index()
    sp = rows.drop_duplicates(KEY).set_index(KEY).proteins_c.map(species)
    for name, col in {"control_final": "quantity_frag_c", "arm_final": "quantity_frag_a",
                      "control_emulated": "emu_c", "arm_emulated": "emu_a",
                      "arm_with_control_shared_ions": "emu_own_c", "arm_with_control_rows": "emu_rows_c"}.items():
        out[name] = ratio_err(rows, col, sp, True)
    print(json.dumps(out))


if __name__ == "__main__":
    main()
