"""Target-only screen of OpenDIA-style candidate peaks on the pass-2 trace dump.

Usage: multipeak_screen.py DIAG_QDIR CONTROL_QDIR FINAL_PARQUET DIANN_REPORT

Same inputs as peak_diag.py (the exp/peak-diag dump of the DIA-NN 1 % precursors' ion traces
and per-cycle presence LLR, verified against the control). For each dumped target row whose
DIA-NN RT lies inside the traced cycles, the script lists the candidates the exp/dia-multipeak
branch would offer: the presence-LLR apex, then up to 4 consensus peaks of the smoothed summed
ion trace (merged across valleys above half the lower maximum, ranked by summed leave-one-out
co-elution). It reports how often a candidate lies within 2 cycles of the DIA-NN RT (the
reach of the selector's choice) and how the single-candidate rules "best co-elution" and
"best matched-filter LLR" would move rows against the presence-LLR apex. The dump holds
targets only, so nothing here measures false discoveries, and agreement with DIA-NN is not
identity truth.
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes  # noqa: E402
from peak_diag import CYCLES, SAME_CYCLES, first_argmax, unpack  # noqa: E402

MAX_PEAKS = 4
MERGE_VALLEY = 0.5
BOUNDARY_SHARE = 0.05
CORE_HALF = 2
MAD_TO_SD = 1.4826


def pearson0(a, b):
    a = a - a.mean()
    b = b - b.mean()
    den = np.sqrt((a * a).sum() * (b * b).sum())
    return 0.0 if den <= 0 else float((a * b).sum() / den)


def coelution(x, lo, hi):
    seg = x[:, lo:hi + 1]
    tot = seg.sum(axis=0)
    return float(sum(max(pearson0(seg[j], tot - seg[j]), 0.0) for j in range(x.shape[0])))


def core(apex, lo, hi, n):
    return min(lo, max(apex - CORE_HALF, 0)), max(hi, min(apex + CORE_HALF, n - 1))


def peaks(x):
    """Consensus peaks of ion traces x (ions x cycles, invalid cycles zeroed): (apex, lo, hi, coel)."""
    n = x.shape[1]
    s = x.sum(axis=0)
    pad = np.concatenate(([0.0], s, [0.0]))
    sm = 0.25 * pad[:-2] + 0.5 * s + 0.25 * pad[2:]
    maxima = [k for k in range(n) if sm[k] > 0 and (k == 0 or sm[k] > sm[k - 1])
              and (k + 1 == n or sm[k] >= sm[k + 1])]
    while True:
        hit = None
        for i in range(len(maxima) - 1):
            a, b = maxima[i], maxima[i + 1]
            if sm[a:b + 1].min() > MERGE_VALLEY * min(sm[a], sm[b]):
                hit = i
                break
        if hit is None:
            break
        a, b = maxima[hit], maxima[hit + 1]
        maxima.pop(hit if sm[b] > sm[a] else hit + 1)
    out = []
    for apex in maxima:
        floor = BOUNDARY_SHARE * sm[apex]
        lo = apex
        while lo > 0 and floor < sm[lo - 1] <= sm[lo]:
            lo -= 1
        hi = apex
        while hi + 1 < n and floor < sm[hi + 1] <= sm[hi]:
            hi += 1
        a, b = core(apex, lo, hi, n)
        out.append((apex, lo, hi, coelution(x, a, b)))
    out.sort(key=lambda p: (-p[3], -sm[p[0]], p[0]))
    return out


def robust_z(s, c, a, b, floor):
    n = len(s)
    pad = np.concatenate(([0.0], s, [0.0]))
    bx = pad[:-2] + s + pad[2:]
    idx = [k for k in range(n) if k < max(a - 1, 0) or k >= b + 1]
    if len(idx) < 3:
        idx = [k for k in range(n) if k < max(c - 3, 0) or k >= c + 4]
    if not idx:
        return 0.0
    bg = bx[idx]
    med = np.median(bg)
    mad = np.median(np.abs(bg - med))
    return float((bx[c] - med) / (MAD_TO_SD * mad + floor))


def mt_llr(x, pred, c, a, b, floor):
    lw = np.sqrt(np.maximum(pred, 0))
    if lw.sum() > 0:
        lw = lw / np.sqrt((lw * lw).sum())
    z = np.array([robust_z(x[j], c, a, b, floor) for j in range(x.shape[0])])
    v = float((lw * np.log1p(np.maximum(z, 0))).sum())
    return np.sign(v) * np.log1p(abs(v))


def run_floor(d):
    """Median nonzero ion intensity over every dumped cycle of the run: most traced cycles are
    off the peak, so this stands in for the branch's chance-peak intensity (decoys are not
    dumped)."""
    vals = []
    for v, rt in zip(d.quant_ion_trace, d.quant_trace_rt):
        x, _, _ = unpack(v, rt)
        x = np.nan_to_num(x).ravel()
        vals.append(x[x > 0])
    v = np.concatenate(vals) if vals else np.array([])
    return float(np.median(v)) if len(v) else 1.0


def run_rows(diag_path, dn, reported):
    cols = ["spec_id", "decoy", "peptide", "charge", "p2_llr", "quant_ion_trace", "quant_trace_rt",
            "quant_ion_pred"]
    d = pq.read_table(diag_path, columns=cols).to_pandas()
    d = d[~d.decoy & (d.quant_ion_trace.map(len) > 0)].copy()
    d["key"] = key_of_andes(d)
    d = d[d.key.isin(dn.index)]
    d = d.sort_values("p2_llr", ascending=False).drop_duplicates("key")
    floor = run_floor(d)
    rows = []
    for r in d.itertuples(index=False):
        x, lc, tt = unpack(r.quant_ion_trace, r.quant_trace_rt)
        valid = np.isfinite(lc)
        x = np.where(valid[None, :], np.nan_to_num(x), 0.0)
        ref = float(dn.loc[r.key])
        if not (tt[valid].min() <= ref <= tt[valid].max()):
            continue
        cyc = float(np.median(np.diff(tt[valid])))
        pred = np.asarray(r.quant_ion_pred, dtype=float)[:x.shape[0]]
        if len(pred) < x.shape[0]:
            pred = np.ones(x.shape[0])
        found = peaks(x)
        cs0 = first_argmax(np.where(valid, lc, -np.inf))
        hold = [p for p in found if p[1] <= cs0 <= p[2]]
        first = (cs0, hold[0][1], hold[0][2] + 1, hold[0][3]) if hold else \
            (cs0, max(cs0 - 1, 0), min(cs0 + 2, CYCLES), coelution(x, *core(cs0, cs0, cs0, CYCLES)))
        cands = [first] + [(p[0], p[1], p[2] + 1, p[3]) for p in found if p[0] != cs0][:MAX_PEAKS]
        hit = [abs(tt[c[0]] - ref) <= SAME_CYCLES * cyc for c in cands]
        mt = [mt_llr(x, pred, c[0], c[1], c[2], floor) for c in cands]
        rows.append({
            "key": r.key, "reported": r.key in reported, "n_cands": len(cands),
            "apex_same": hit[0], "any_same": any(hit),
            "top1_same": bool(found) and abs(tt[found[0][0]] - ref) <= SAME_CYCLES * cyc,
            "coel_same": hit[int(np.argmax([c[3] for c in cands]))],
            "mt_same": hit[int(np.argmax(mt))],
        })
    return pd.DataFrame(rows), floor


def summary(t):
    def moved(col):
        return {"rescued": int((~t.apex_same & t[col]).sum()), "lost": int((t.apex_same & ~t[col]).sum())}
    return {
        "rows_inside": len(t), "apex_same": int(t.apex_same.sum()),
        "any_candidate_same": int(t.any_same.sum()),
        "wrong_apex_rescuable": int((~t.apex_same & t.any_same).sum()),
        "wrong_apex": int((~t.apex_same).sum()),
        "median_candidates": float(t.n_cands.median()),
        "rule_best_coelution": moved("coel_same"), "rule_best_mt_llr": moved("mt_same"),
        "rule_consensus_top1": moved("top1_same"),
    }


def main():
    dqdir, _cqdir, fin, rep = sys.argv[1:5]
    a = pq.read_table(fin, columns=["filename", "peptide", "charge"]).to_pandas()
    a["key"] = key_of_andes(a)
    dn = pq.read_table(rep, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence",
                                     "Precursor.Charge", "RT"]).to_pandas()
    dn = dn[dn["Q.Value"] <= 0.01].copy()
    dn["key"] = (dn["Stripped.Sequence"] + "/" + dn["Modified.Sequence"].str.count("UniMod:35").astype(str)
                 + "/" + dn["Precursor.Charge"].astype(str))
    tables = []
    for path in sorted(glob.glob(os.path.join(dqdir, "dia_pass2", "*.parquet"))):
        run = os.path.basename(path)[:-len(".parquet")]
        ref = dn[dn.Run == run].drop_duplicates("key").set_index("key").RT
        t, floor = run_rows(path, ref, set(a.loc[a.filename == run, "key"]))
        t["run"] = run
        print(run, json.dumps({"floor": floor, **summary(t)}), flush=True)
        tables.append(t)
    t = pd.concat(tables)
    for name, sub in [("all", t), ("reported", t[t.reported]), ("missed", t[~t.reported])]:
        print(name, json.dumps(summary(sub)), flush=True)


if __name__ == "__main__":
    main()
