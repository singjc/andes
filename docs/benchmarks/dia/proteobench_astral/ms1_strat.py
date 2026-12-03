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
the label-free two-group split.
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
    centre = "nocentre" not in opts
    pattern = next((o.split("=", 1)[1] for o in opts if o.startswith("groups=")), None)
    rng = np.random.default_rng(0)
    rep = pq.read_table(src).to_pandas()
    F, M = mw.wide(rep, centre)
    groups = mw.groups_by(F, pattern) if pattern else mw.replicate_groups(F)
    level = F.mean(axis=1)
    edges = np.quantile(level, np.linspace(0, 1, STRATA + 1)[1:-1])
    strat = np.searchsorted(edges, level.values)
    ws = []
    for k in range(STRATA):
        sel = strat == k
        d = mw.infer(F[sel], M[sel], groups)
        se = r_se(F[sel], M[sel], groups, rng) if gate else np.nan
        off = gate and d["r"] + 2 * se < 1.0
        ws.append(0.0 if off else float(np.clip(d["w"], 0.0, 1.0)))
        print(f"stratum {k + 1} (log2 {level[sel].min():.1f}-{level[sel].max():.1f}, n {int(sel.sum())}): "
              f"vF {d['vF']:.4f} vM {d['vM']:.4f} c {d['c']:.4f} r {d['r']:.3f} (se {se:.3f}) vE {d['vE']:.4f} "
              f"w {d['w']:.3f}{' gated to 0' if off else ''}", flush=True)
    key = rep.peptide + "/" + rep.charge.astype(str)
    has = rep.quantity > 0
    both = has & (rep.quantity_ms1 > 0)
    frag_only = (has & ~both).groupby(key).transform("any").values
    lf = np.log2(rep.quantity.where(has))
    if centre:
        lf = lf - lf.groupby(rep.filename).transform("median")
    pl = lf.groupby(key).transform("mean").values
    w = np.asarray(ws)[np.searchsorted(edges, np.nan_to_num(pl, nan=-np.inf))]
    mix = rep.quantity ** (1 - w) * rep.quantity_ms1.where(both) ** w
    rep["quantity"] = np.where(frag_only | ~both.values, rep.quantity, mix)
    rep["quantity_normalized"] = rep.quantity
    print(f"weights by stratum {[round(x, 3) for x in ws]}; mixed rows {int((~frag_only & both.values).sum())} of {len(rep)}")
    pq.write_table(pa.Table.from_pandas(rep, preserve_index=False), out)


if __name__ == "__main__":
    main()
