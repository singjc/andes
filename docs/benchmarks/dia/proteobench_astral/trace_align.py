"""trace_align.py <quant_dir> <dia_quant.parquet> <out_dir>: cross-run alignment of each precursor's
fragment traces, an offline test (quant_dir from an extract with ANDES_EXP_TRACE_KEYS, so its
pass-2 tables carry quant_ion_trace and quant_trace_rt for the reported precursors).

For each reported row: its study ions (quant_lab's base plan: finalize's 8 ions and mixture
scales) give a summed trace above background over the 73 traced cycles. The runs are aligned on
the window centres of the precursors reported in at least 3 runs (each run's offset from the
precursors' median centre, binned medians over RT, interpolated). For run r, every other run's
summed trace (unit sum) is mapped onto r's cycles and their median per cycle is the consensus.
Arms (window half-width h: the run's own, from its windows):

  base   the stored window, areas recomputed from the traces (checks the reimplementation)
  proj   the window centred on the consensus apex (no shift)
  xcN    the consensus shifted onto r's trace by the shift within +-N*h cycles of highest
         Pearson correlation; the window centred on the shifted consensus apex
  gN     xcN, taken only where its ions co-elute better than in the stored window (mean
         correlation of the study ions with the others' sum over the window's apex +-2h)
  l1     xc1, taken only where the row's study ions hold less signal above background in the
         stored window than background (their scaled areas below the window's cycles times
         their scaled backgrounds), where the own apex is least reliable
  bproj  the window centred on the consensus apex within +-2h of the stored window's centre
         (banded)
  bg1    bproj, taken only where its ions co-elute better (as gN)
  bl1    bproj, taken only where the row holds less signal than background (as l1)
  snr    bproj where the own apex is less reliable than the alignment: per run, the rows with a
         consensus are split into 10 equal-count bins of own signal over background (as l1);
         the mean square offset of bproj from the stored centre in the highest bin estimates the
         alignment's variance, and a bin whose mean square exceeds twice that (own-apex variance
         above the alignment's) takes bproj
  mf     the stored window, each ion's area being its least-squares scale on the consensus over
         the window widened by h each side (after background) times the consensus sum over the
         window: a matched filter that borrows the other runs' elution shape without moving

Cross-run ion consistency arms (the stored window; r is an ion's Pearson correlation, over the
window widened by h each side, with the leave-one-run-out consensus mapped onto the run's time):
  cs8    finalize's ion choice (8 ions, exclmaj last) ranked by the median of r over the
         precursor's runs instead of the median stored co-elution correlation; the same ions in
         every run
  rws    base's 8 ions, each giving an estimate of the precursor (scaled area over its median
         share of the 8 over the runs), combined with weights r^2 / (1 - r^2), the signal-to-noise
         power a correlation r with the true shape implies, r the ion's median over the runs (one
         set of weights per precursor); on base's scale (shares sum to 1)
  rwr    rws with each run's own r (an ion interfered in one run loses weight in that run only)

Areas follow pass 2 (each ion's sum over the window less its background: its median over the
valid cycles within 6h of the apex and more than h outside the window, 0 with fewer than 4);
the quantity is finalize's (quant_lab.base_quantity). Each arm's table is written for rt_norm.py.
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ion_arms as ia  # noqa: E402
import quant_lab as ql  # noqa: E402

CYCLES = 73
BG_REACH_HALF_WIDTHS = 6
BG_MIN_CYCLES = 4
CORR_HALF_WIDTHS = 2
MIN_RUNS_FOR_DRIFT = 3
DRIFT_BIN_PRECURSORS = 400
SHIFTS = (1, 2)
ARMS = ["base", "proj"] + [f"xc{s}" for s in SHIFTS] + [f"g{s}" for s in SHIFTS] + ["l1", "bproj", "bg1", "bl1", "mf"]
AREA_ARMS = {"mf"}
BAND_HALF_WIDTHS = 2
SNR_BINS = 10
CONSISTENCY_ARMS = ["cs8", "rws", "rwr"]
MAX_CORR = 0.99


def load_traces(qdir, stem, rows):
    path = ia.pass2_path(qdir, stem)
    cols = ["peptide", "charge", "decoy", "quant_frag", "quant_rt_lo", "quant_rt_hi",
            "quant_ion_trace", "quant_trace_rt"]
    if "xfer" in pq.read_schema(path).names:
        cols.append("xfer")
    t = pq.read_table(path, columns=cols)
    t = t.filter(pc.invert(t["decoy"]))
    t = t.filter(pc.greater(pc.list_value_length(t["quant_trace_rt"]), 0))
    m = ia.match_rows(t.to_pandas(), rows)
    return m[["peptide", "charge", "quant_rt_lo", "quant_rt_hi", "quant_ion_trace", "quant_trace_rt"]]


def areas(X, valid, lo, hi, h):
    """Per-ion (area above background, background) over window lo..=hi of traces X (ions x cycles)."""
    apex = (lo + hi) // 2
    reach = BG_REACH_HALF_WIDTHS * h
    k = np.arange(CYCLES)
    bgc = valid & (np.abs(k - apex) <= reach) & ((k + h < lo) | (k >= hi + 1 + h))
    if bgc.sum() < BG_MIN_CYCLES:
        b = np.zeros(X.shape[0])
    else:
        b = np.median(X[:, bgc], axis=1)
    w = X[:, lo:hi + 1]
    a = np.where(np.isfinite(w), np.maximum(w - b[:, None], 0.0), 0.0).sum(axis=1)
    return a, b


def coelution(X, valid, apex, h, ions):
    """Mean Pearson correlation of each of `ions` with the sum of the other ions over apex +-2h."""
    k = np.arange(max(0, apex - CORR_HALF_WIDTHS * h), min(CYCLES, apex + CORR_HALF_WIDTHS * h + 1))
    k = k[valid[k]]
    if len(k) < 4 or len(ions) < 2:
        return -np.inf
    Y = np.nan_to_num(X[:, k])
    tot = Y.sum(axis=0)
    cs = []
    for j in ions:
        a, r = Y[j], tot - Y[j]
        sa, sr = a.std(), r.std()
        cs.append(0.0 if sa == 0 or sr == 0 else float(np.corrcoef(a, r)[0, 1]))
    return float(np.mean(cs))


def drift_curves(cent, runs):
    """Per run: (bin centres on the reference time, median offset), the reference being each
    precursor's median window centre over the runs that report it (at least 3)."""
    w = cent.reindex(columns=runs)
    ref = w.median(axis=1)
    ok = w.notna().sum(axis=1) >= MIN_RUNS_FOR_DRIFT
    out = {}
    for r in runs:
        s = ok & w[r].notna()
        x, d = ref[s].values, (w[r] - ref)[s].values
        o = np.argsort(x)
        nb = max(1, len(o) // DRIFT_BIN_PRECURSORS)
        parts = np.array_split(o, nb)
        out[r] = (np.array([x[p].mean() for p in parts]), np.array([np.median(d[p]) for p in parts]))
    return out


def offset(c, t):
    x, d = c
    return np.interp(t, x, d) if len(d) > 1 else np.full(np.shape(t), d[0])


def to_ref(c, t):
    """Run time to reference time: t - offset(t), offset evaluated at a fixed-point estimate."""
    u = t - offset(c, t)
    return t - offset(c, u)


def snr_weight(r):
    """Signal-to-noise power implied by a correlation r with the true shape: r^2 / (1 - r^2)."""
    c = np.clip(np.nan_to_num(r, nan=0.0), 0.0, MAX_CORR)
    return c * c / (1.0 - c * c)


def consistency_arms(vals, plan, order, area0, rcons):
    """cs8, rws and rwr (see the module doc) from each row's ion correlations with the
    leave-one-run-out consensus; rows of a precursor without any keep base."""
    for arm in CONSISTENCY_ARMS:
        vals[arm] = list(vals["base"])
    by = {}
    for i, sk in enumerate(order):
        by.setdefault(sk[1], []).append(i)
    changed_sel, n_keys = 0, 0
    mr_all = []
    for key, idx in by.items():
        if not any(order[i] in rcons for i in idx):
            continue
        p = plan[key]
        ms = p["ms"]
        n = len(ms)
        fit = lambda v: np.r_[v, np.full(max(0, n - len(v)), np.nan)][:n]
        Rm = np.array([fit(rcons[order[i]]) if order[i] in rcons else np.full(n, np.nan) for i in idx])
        A = np.array([fit(area0[order[i]]) for i in idx])
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            mr = np.nanmedian(Rm, axis=0)
        n_keys += 1
        mr_all.append(mr[np.isfinite(mr)])
        sel2 = ql.ranked(mr, p["maj"])
        if set(sel2.tolist()) != set(p["sel"].tolist()):
            changed_sel += 1
        for j, i in enumerate(idx):
            s, (pep, z) = order[i]
            vals["cs8"][i] = (s, pep, z, ql.base_quantity({"sel": sel2, "ms": ms}, A[j]))
        sel = p["sel"][p["sel"] < n]
        V = np.where(np.isfinite(A[:, sel]), np.maximum(A[:, sel], 0.0), 0.0) * ms[sel]
        tot = V.sum(axis=1)
        ok = tot > 0
        if not ok.any():
            continue
        sh = np.median(V[ok] / tot[ok, None], axis=0)
        if sh.sum() <= 0:
            continue
        sh = sh / sh.sum()
        use = sh > 0
        G = snr_weight(Rm[:, sel])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            gs = np.nan_to_num(np.nanmedian(np.where(np.isfinite(Rm[:, sel]), G, np.nan), axis=0))
        for arm, W in (("rws", np.broadcast_to(gs, G.shape)), ("rwr", G)):
            for j, i in enumerate(idx):
                w = W[j] * use
                if w.sum() <= 0 or tot[j] <= 0:
                    continue
                q = float((w[use] * V[j, use] / sh[use]).sum() / w.sum())
                s, (pep, z) = order[i]
                vals[arm][i] = (s, pep, z, q if q > 0 else np.nan)
    m = np.concatenate(mr_all) if mr_all else np.array([np.nan])
    print(f"consistency: {n_keys} precursors with a consensus correlation; cs8 changes the ion set of "
          f"{changed_sel}; median ion correlation quartiles {np.nanpercentile(m, [25, 50, 75]).round(3).tolist()}",
          flush=True)


def main():
    qdir, src, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    rep = pq.read_table(src).to_pandas()
    runs = sorted(rep.filename.unique())
    per_run = {s: ql.load(qdir, s, rep[rep.filename == s]) for s in runs}
    plan = ql.plans(per_run, runs)
    tr = {}
    for s in runs:
        t = load_traces(qdir, s, rep[rep.filename == s])
        tr[s] = {(p, z): i for i, (p, z) in enumerate(zip(t.peptide, t.charge))}, t
        print(f"{s}: {len(t)} reported rows with traces of {int((rep.filename == s).sum())}", flush=True)
    rows = {}
    for s in runs:
        idx, t = tr[s]
        m = per_run[s]
        for i, key in enumerate(zip(m.peptide, m.charge)):
            j = idx.get(key)
            if j is None or key not in plan:
                continue
            rt = np.asarray(t.quant_trace_rt.iat[j], float)
            if len(rt) != CYCLES:
                continue
            flat = np.asarray(t.quant_ion_trace.iat[j], float)
            n = len(flat) // CYCLES
            X = flat.reshape(n, CYCLES)
            valid = np.isfinite(X).all(axis=0)
            lo = int(np.argmin(np.abs(rt - t.quant_rt_lo.iat[j])))
            hi = int(np.argmin(np.abs(rt - t.quant_rt_hi.iat[j])))
            if hi <= lo:
                continue
            rows[(s, key)] = (rt, X, valid, lo, hi)
    print(f"rows with traces and windows: {len(rows)}", flush=True)
    hs = {s: int(np.median([(v[4] - v[3]) // 2 for (r, _), v in rows.items() if r == s])) for s in runs}
    print("half-widths: " + ", ".join(f"{s[-6:]} {h}" for s, h in hs.items()), flush=True)
    cent = pd.Series({(k[0], k[1], s): v[0][(v[3] + v[4]) // 2] for (s, k), v in rows.items()})
    cent.index.names = ["peptide", "charge", "filename"]
    curves = drift_curves(cent.unstack("filename"), runs)
    summed = {}
    for (s, key), (rt, X, valid, lo, hi) in rows.items():
        p = plan[key]
        sel = p["sel"][p["sel"] < X.shape[0]]
        _, b = areas(X, valid, lo, hi, hs[s])
        S = np.where(valid, (np.maximum(np.nan_to_num(X[sel]) - b[sel, None], 0.0) * p["ms"][sel, None]).sum(axis=0), np.nan)
        tot = np.nansum(S)
        summed[(s, key)] = (to_ref(curves[s], rt), S / tot if tot > 0 else None)
    by_key = {}
    for (s, key) in rows:
        by_key.setdefault(key, []).append(s)
    vals = {a: [] for a in ARMS}
    moved = {a: 0 for a in ARMS}
    n_cons = 0
    dpos, dxc = [], []
    gate = []
    rcons, area0, order = {}, {}, []
    for (s, key), (rt, X, valid, lo, hi) in rows.items():
        h = hs[s]
        p = plan[key]
        sel = p["sel"][p["sel"] < X.shape[0]]
        row = (s, key[0], key[1])
        a0, b0 = areas(X, valid, lo, hi, h)
        area0[(s, key)] = a0
        order.append((s, key))
        res = {"base": (lo, hi)}
        res_area = {}
        own_ref = summed[(s, key)][0]
        cons = []
        for o in by_key[key]:
            if o == s:
                continue
            t_o, S_o = summed[(o, key)]
            if S_o is None:
                continue
            ok = np.isfinite(S_o)
            if ok.sum() < 4:
                continue
            cons.append(np.interp(own_ref, t_o[ok], S_o[ok], left=np.nan, right=np.nan))
        S_r = summed[(s, key)][1]
        if len(cons) >= 1 and S_r is not None:
            C = np.nanmedian(np.array(cons), axis=0) if len(cons) > 1 else cons[0]
            if np.isfinite(C).sum() >= 4:
                n_cons += 1
                kk = np.arange(max(0, lo - h), min(CYCLES, hi + h + 1))
                kk = kk[valid[kk] & np.isfinite(C[kk])]
                if len(kk) >= 4:
                    Yc = np.nan_to_num(X[:, kk])
                    Yc = Yc - Yc.mean(axis=1, keepdims=True)
                    Cc = C[kk] - C[kk].mean()
                    den = np.linalg.norm(Yc, axis=1) * np.linalg.norm(Cc)
                    with np.errstate(all="ignore"):
                        rcons[(s, key)] = np.where(den > 0, Yc @ Cc / den, np.nan)
                capex = int(np.nanargmax(C))
                dpos.append(capex - (lo + hi) // 2)
                res["proj"] = (capex - h, capex + h)
                oc = (lo + hi) // 2
                band = np.full(CYCLES, np.nan)
                bl, bh = max(0, oc - BAND_HALF_WIDTHS * h), min(CYCLES, oc + BAND_HALF_WIDTHS * h + 1)
                band[bl:bh] = C[bl:bh]
                cb_ok = np.isfinite(band).any()
                fl, fh = max(0, lo - h), min(CYCLES, hi + h + 1)
                k = np.arange(fl, fh)
                k = k[valid[k] & np.isfinite(C[k])]
                cw = C[lo:hi + 1]
                if len(k) >= 4 and np.isfinite(cw).all() and (C[k] ** 2).sum() > 0:
                    xb = np.nan_to_num(X[:, k]) - b0[:, None]
                    scale = np.maximum(xb @ C[k] / (C[k] ** 2).sum(), 0.0)
                    res_area["mf"] = scale * cw.sum()
                if cb_ok:
                    cb = int(np.nanargmax(band))
                    res["bproj"] = (cb - h, cb + h)
                    if coelution(X, valid, cb, h, sel) > coelution(X, valid, oc, h, sel):
                        res["bg1"] = (cb - h, cb + h)
                    sig = (np.maximum(a0[sel], 0.0) * p["ms"][sel]).sum()
                    bgw = (hi - lo + 1) * (np.maximum(b0[sel], 0.0) * p["ms"][sel]).sum()
                    if sig < bgw:
                        res["bl1"] = (cb - h, cb + h)
                for N in SHIFTS:
                    best, bs = -np.inf, 0
                    for sh in range(-N * h, N * h + 1):
                        cs = np.roll(C, sh)
                        if sh > 0:
                            cs[:sh] = np.nan
                        elif sh < 0:
                            cs[sh:] = np.nan
                        ok = np.isfinite(cs) & np.isfinite(S_r)
                        if ok.sum() < 4:
                            continue
                        x, y = cs[ok], S_r[ok]
                        if x.std() == 0 or y.std() == 0:
                            continue
                        c = float(np.corrcoef(x, y)[0, 1])
                        if c > best:
                            best, bs = c, sh
                    a = capex + bs
                    if N == 1:
                        dxc.append(a - (lo + hi) // 2)
                    res[f"xc{N}"] = (a - h, a + h)
                    c_new = coelution(X, valid, a, h, sel)
                    c_old = coelution(X, valid, (lo + hi) // 2, h, sel)
                    res[f"g{N}"] = (a - h, a + h) if c_new > c_old else (lo, hi)
                    if N == 1:
                        sig = (np.maximum(a0[sel], 0.0) * p["ms"][sel]).sum()
                        bgw = (hi - lo + 1) * (np.maximum(b0[sel], 0.0) * p["ms"][sel]).sum()
                        res["l1"] = (a - h, a + h) if sig < bgw else (lo, hi)
        for arm in ARMS:
            if arm in AREA_ARMS:
                a = res_area.get(arm)
                if a is not None:
                    moved[arm] += 1
                vals[arm].append(row + (ql.base_quantity(p, a0 if a is None else a),))
                continue
            w = res.get(arm, (lo, hi))
            wl, wh = w
            if wl < 0 or wh >= CYCLES or not valid[wl:wh + 1].all():
                wl, wh = lo, hi
            if (wl, wh) != (lo, hi):
                moved[arm] += 1
            a, _ = areas(X, valid, wl, wh, h) if (wl, wh) != (lo, hi) else (a0, None)
            vals[arm].append(row + (ql.base_quantity(p, a),))
        sig = (np.maximum(a0[sel], 0.0) * p["ms"][sel]).sum()
        bgw = (hi - lo + 1) * (np.maximum(b0[sel], 0.0) * p["ms"][sel]).sum()
        w = res.get("bproj")
        gate.append((s, sig / bgw if bgw > 0 else np.inf, np.nan if w is None else w[0] + h - (lo + hi) // 2))
    consistency_arms(vals, plan, order, area0, rcons)
    vals["snr"] = list(vals["base"])
    g = pd.DataFrame(gate, columns=["run", "snr", "d"])
    for r, gr in g.groupby("run"):
        ok = gr[gr.d.notna()]
        o = ok.sort_values("snr", kind="stable")
        parts = np.array_split(o.index.values, SNR_BINS)
        ms = [float(np.mean(ok.d.loc[q].values ** 2)) for q in parts]
        align_var = ms[-1]
        move = np.zeros(len(g), bool)
        bins_moved = 0
        for q, m2 in zip(parts, ms):
            if m2 > 2 * align_var:
                move[q] = True
                bins_moved += 1
        for i in np.flatnonzero(move):
            vals["snr"][i] = vals["bproj"][i]
        print(f"snr gate {r[-12:]}: offset mean square per SNR bin " + " ".join(f"{m:.2f}" for m in ms)
              + f"; {bins_moved} bins moved ({int(move.sum())} rows)", flush=True)
    print(f"rows with a consensus: {n_cons}; moved: " + ", ".join(f"{a} {moved[a]}" for a in ARMS), flush=True)
    for name, d in (("consensus apex - own centre", dpos), ("xc1 centre - own centre", dxc)):
        v, c = np.unique(np.clip(d, -6, 6), return_counts=True)
        print(f"{name} (cycles, clipped at 6): " + " ".join(f"{int(a)}:{int(b)}" for a, b in zip(v, c)), flush=True)
    keep = [c for c in rep.columns if c != "species"]
    rep["species"] = rep.proteins.map(ia.species)
    for arm, v in vals.items():
        q = pd.DataFrame(v, columns=["filename", "peptide", "charge", "q"])
        e = rep.drop(columns=["quantity", "quantity_normalized"]).merge(q, on=["filename", "peptide", "charge"], how="left")
        e["quantity"] = e.q.where(e.q > 0).fillna(e.quantity_frag)
        e = e.drop(columns=["q"])
        rel = (e.quantity / e.quantity_frag - 1).abs()
        print(f"{arm} equals quantity_frag: {int((rel < 1e-4).sum())} of {int(rel.notna().sum())}", flush=True)
        e["quantity_normalized"] = e.quantity
        pq.write_table(pa.Table.from_pandas(e[keep], preserve_index=False), os.path.join(out, f"{arm}.dia_quant.parquet"))


if __name__ == "__main__":
    main()
