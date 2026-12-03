"""ms1_strat.py <dia_quant.parquet> <out.dia_quant.parquet>: fragment x MS1 mix with the weight of
ms1_weight.py inferred within each fifth of fragment intensity.

The precursors with a fragment and an MS1 quantity in every run are split into five equal-count
strata by their mean run-centred log2 fragment quantity; ms1_weight.infer gives a weight per
stratum (one replicate split for all, from all of them). A row's quantity becomes
fragment^(1-w) x MS1^w with the weight of its precursor's stratum (by the same mean over the runs
it is reported in, against the strata's edges), for precursors with an MS1 quantity in every
reported run; other precursors keep the fragment quantity (rt_norm.py's geoP rule). The output is
for rt_norm.py (arm frag). With a third argument `gate`, a stratum where MS1 is more compressed
than the fragment (r plus two bootstrap standard errors below 1) keeps the fragment (w = 0):
compression is a bias the variance-based weight undercounts against the true ratio.
Further arguments: `nocentre` keeps each run's level (a dilution series, see ms1_weight.wide), and
`groups=REGEX` takes the replicate groups from the run names (ms1_weight.groups_by) instead of
the label-free two-group split. `pp` replaces the stratum's mean signal variance S_FF in the
compression term of the weight by the precursor's own, D = its variance of log2 fragment over its
reported runs less (n-1)/n x the stratum's noise vF (at least 0): a precursor that changes more
loses more to MS1's compression and gets less MS1. `strict` gates a stratum as soon as r < 1.
`low` strata by the precursor's lowest run-centred log2 fragment over its runs instead of its
mean: MS1's compression grows as the signal falls, so a ratio is compressed by the level of its
low end. `nn` takes the replicate groups as nearest-run pairs (ms1_weight.nearest_pairs), which
scale to any number of runs. `mono` gates from the lowest stratum up and stops at the first
stratum that is not compressed: MS1's compression grows as the signal falls, so a compressed
stratum above one that is not is taken for noise in r. `only=K` mixes stratum K alone (a
diagnostic).
"""
import os
import sys

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ms1_weight as mw  # noqa: E402

STRATA = 5
BOOT = 100


def r_se(F, M, groups, rng):
    """Bootstrap standard error (over precursors) of MS1's compression r against the fragment."""
    n = len(F)
    rs = []
    for _ in range(BOOT):
        i = rng.integers(0, n, n)
        rs.append(mw.infer(F.iloc[i], M.iloc[i], groups)["r"])
    return float(np.std(rs, ddof=1))


def main():
    src, out = sys.argv[1:3]
    opts = sys.argv[3:]
    gate = "gate" in opts
    strict = "strict" in opts
    per_prec = "pp" in opts
    low = "low" in opts
    mono = "mono" in opts
    centre = "nocentre" not in opts
    pattern = next((o.split("=", 1)[1] for o in opts if o.startswith("groups=")), None)
    rng = np.random.default_rng(0)
    rep = pq.read_table(src).to_pandas()
    F, M = mw.wide(rep, False)
    run_med = F.median(axis=0) if centre else F.median(axis=0) * 0.0
    F, M = F - run_med, (M - M.median(axis=0)) if centre else M
    groups = mw.groups_by(F, pattern) if pattern else mw.nearest_pairs(F) if "nn" in opts else mw.replicate_groups(F)
    if "nn" in opts:
        print(f"nearest-run pairs: {len(groups)}")
    level = F.min(axis=1) if low else F.mean(axis=1)
    edges = np.quantile(level, np.linspace(0, 1, STRATA + 1)[1:-1])
    strat = np.searchsorted(edges, level.values)
    ws, terms = [], []
    for k in range(STRATA):
        sel = strat == k
        d = mw.infer(F[sel], M[sel], groups)
        se = r_se(F[sel], M[sel], groups, rng) if gate and not strict else np.nan
        off = (strict and d["r"] < 1.0) or (gate and not strict and d["r"] + 2 * se < 1.0)
        off = off and (not mono or all(t is None for t in terms))
        ws.append(0.0 if off else float(np.clip(d["w"], 0.0, 1.0)))
        terms.append(None if off else d)
        print(f"stratum {k + 1} (log2 {level[sel].min():.1f}-{level[sel].max():.1f}, n {int(sel.sum())}): "
              f"vF {d['vF']:.4f} vM {d['vM']:.4f} c {d['c']:.4f} r {d['r']:.3f} (se {se:.3f}) vE {d['vE']:.4f} "
              f"w {d['w']:.3f}{' gated to 0' if off else ''}", flush=True)
    key = rep.peptide + "/" + rep.charge.astype(str)
    has = rep.quantity > 0
    both = has & (rep.quantity_ms1 > 0)
    frag_only = (has & ~both).groupby(key).transform("any").values
    lf = np.log2(rep.quantity.where(has))
    if centre:
        lf = lf - rep.filename.map(run_med).values
    pl = lf.groupby(key).transform("mean").values
    pk = lf.groupby(key).transform("min").values if low else pl
    sk = np.searchsorted(edges, np.nan_to_num(pk, nan=-np.inf))
    w = np.asarray(ws)[sk]
    only = next((int(o.split("=", 1)[1]) for o in opts if o.startswith("only=")), None)
    if only is not None:
        w = np.where(sk == only - 1, w, 0.0)
    if per_prec:
        n_i = lf.groupby(key).transform("count").values
        pv = (lf ** 2).groupby(key).transform("mean").values - pl ** 2
        w = np.zeros(len(rep))
        for k, d in enumerate(terms):
            if d is None:
                continue
            m = sk == k
            q = (n_i[m] - 1) / n_i[m]
            D = np.maximum(pv[m] - q * d["vF"], 0.0)
            num = q * (d["vF"] - d["c"])
            den = q * (d["vF"] + d["vM"] - 2 * d["c"]) + (d["r"] - 1) ** 2 * D + d["vE"]
            w[m] = np.clip(np.where(den > 0, num / den, 0.0), 0.0, 1.0)
        w = np.nan_to_num(w)
        print(f"per-precursor weights: median {np.median(w[w > 0]) if (w > 0).any() else 0:.3f}, "
              f"quartiles {np.round(np.quantile(w, [0.25, 0.5, 0.75]), 3).tolist()}")
    mix = rep.quantity ** (1 - w) * rep.quantity_ms1.where(both) ** w
    rep["quantity"] = np.where(frag_only | ~both.values, rep.quantity, mix)
    rep["quantity_normalized"] = rep.quantity
    print(f"weights by stratum {[round(x, 3) for x in ws]}; mixed rows {int((~frag_only & both.values).sum())} of {len(rep)}")
    pq.write_table(pa.Table.from_pandas(rep, preserve_index=False), out)


if __name__ == "__main__":
    main()
