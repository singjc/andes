"""Why pass 2 takes another cycle than DIA-NN inside the traced span, from dumped traces.

Usage: peak_diag.py DIAG_QDIR CONTROL_QDIR FINAL_PARQUET DIANN_REPORT

DIAG_QDIR is an extract of the control (presence-LLR apex, no RT prior) by the
exp/peak-diag build with ANDES_EXP_TRACE_KEYS listing the DIA-NN 1 % precursors.
Its quant_ion_trace holds each listed target row's ion intensities over the 73
traced cycles, then the per-cycle presence LLR; quant_trace_rt holds the cycle
RTs. The script first requires the diagnostic extract to reproduce the
control's p2_rtstar and p2_llr on every row, and the dumped presence LLR to
reproduce each dumped row's apex and p2_llr. It then compares the selected
cycle with the cycle nearest the DIA-NN RT, and replays alternative apex rules
on the same traces. Agreement with DIA-NN is not identity truth.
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

CYCLES = 73
SAME_CYCLES = 2
NEAR_CYCLES = 2
COELUTE_HALF = 3
TOP_SUBSET = 6
LLR_TOL = 1e-3
RT_TOL_MIN = 1e-4


def unpack(trace, rt):
    """Return ion intensities (ions x cycles), presence LLR and cycle RTs of one row."""
    v = np.asarray(trace, dtype=float)
    if len(v) % CYCLES or len(v) < 2 * CYCLES:
        raise ValueError(f"trace length {len(v)} is not (ions + 1) x {CYCLES}")
    m = v.reshape(-1, CYCLES)
    return m[:-1], m[-1], np.asarray(rt, dtype=float)


def first_argmax(v):
    w = np.where(np.isfinite(v), v, -np.inf)
    return int(np.argmax(w))


def coelution(x, k):
    """Mean Pearson correlation of the ions present at k with their summed trace over k +- 3."""
    lo, hi = max(0, k - COELUTE_HALF), min(x.shape[1], k + COELUTE_HALF + 1)
    seg = np.nan_to_num(x[:, lo:hi])
    tot = seg.sum(axis=0)
    present = np.nan_to_num(x[:, k]) > 0
    if present.sum() == 0 or hi - lo < 3 or tot.std() == 0:
        return np.nan
    cs = []
    for ion in seg[present]:
        cs.append(0.0 if ion.std() == 0 else float(np.corrcoef(ion, tot)[0, 1]))
    return float(np.mean(cs))


def rules(x, lc):
    """Apex cycle under each replayed rule."""
    s = np.nansum(np.nan_to_num(x), axis=0)
    valid = np.isfinite(lc)
    lcv = np.where(valid, lc, -np.inf)
    out = {"presence_llr": first_argmax(lcv)}
    pad = np.concatenate(([-np.inf], lcv, [-np.inf]))
    smooth = np.where(valid, np.where(np.isfinite(pad[:-2]), pad[:-2], 0) + lcv
                      + np.where(np.isfinite(pad[2:]), pad[2:], 0), -np.inf)
    out["llr_sum3"] = first_argmax(smooth)
    tied = lcv == lcv.max()
    out["llr_ties_by_intensity"] = int(np.argmax(np.where(tied, s, -np.inf)))
    out["llr_plus_log_intensity"] = first_argmax(np.where(valid, lcv + np.log10(s + 1), -np.inf))
    out["intensity"] = int(np.argmax(np.where(valid, s, -np.inf)))
    return out, s


def run_rows(diag_path, ctrl_path, dn, reported):
    cols = ["spec_id", "decoy", "peptide", "charge", "p2_rtstar", "p2_llr"]
    d = pq.read_table(diag_path, columns=cols + ["quant_ion_trace", "quant_trace_rt"]).to_pandas()
    c = pq.read_table(ctrl_path, columns=cols).to_pandas()
    if not d.spec_id.equals(c.spec_id):
        raise ValueError(f"{diag_path}: row order differs from the control")
    for col in ["p2_rtstar", "p2_llr"]:
        if not np.array_equal(d[col].to_numpy(), c[col].to_numpy(), equal_nan=True):
            raise ValueError(f"{diag_path}: {col} differs from the control")
    d = d[~d.decoy & (d.quant_ion_trace.map(len) > 0)].copy()
    d["key"] = key_of_andes(d)
    d = d[d.key.isin(dn.index)]
    d = d.sort_values("p2_llr", ascending=False).drop_duplicates("key")
    rows = []
    for r in d.itertuples(index=False):
        x, lc, tt = unpack(r.quant_ion_trace, r.quant_trace_rt)
        apex, s = rules(x, lc)
        a = apex["presence_llr"]
        if abs(tt[a] - r.p2_rtstar) > RT_TOL_MIN or abs(lc[a] - r.p2_llr) > LLR_TOL:
            raise ValueError(f"{r.spec_id}: dumped presence LLR does not reproduce the apex")
        valid = np.isfinite(lc)
        cycle = float(np.median(np.diff(tt[valid])))
        ref = float(dn.loc[r.key])
        inside = tt[valid].min() <= ref <= tt[valid].max()
        near = int(np.argmin(np.where(valid, np.abs(tt - ref), np.inf)))
        lo, hi = max(0, near - NEAR_CYCLES), min(CYCLES, near + NEAR_CYCLES + 1)
        b = lo + first_argmax(lc[lo:hi])
        agree = {k: abs(tt[v] - ref) <= SAME_CYCLES * cycle for k, v in apex.items()}
        nx = np.nan_to_num(x)
        rows.append({
            "key": r.key, "reported": r.key in reported, "inside": inside,
            "same": agree["presence_llr"], **{f"agree_{k}": v for k, v in agree.items()},
            "llr_apex": lc[a], "llr_ref": lc[b], "tie": lc[b] == lc[a],
            "n_apex": int((nx[:, a] > 0).sum()), "n_ref": int((nx[:, b] > 0).sum()),
            "n6_apex": int((nx[:TOP_SUBSET, a] > 0).sum()), "n6_ref": int((nx[:TOP_SUBSET, b] > 0).sum()),
            "int_apex": s[a], "int_ref": s[b],
            "cor_apex": coelution(x, a), "cor_ref": coelution(x, b),
            "offset_cycles": (tt[a] - ref) / cycle,
        })
    return pd.DataFrame(rows)


def summary(t):
    wrong = t[t.inside & ~t.same]
    out = {"rows": len(t), "inside": int(t.inside.sum()), "same": int(t.same.sum()),
           "inside_wrong": len(wrong)}
    if len(wrong):
        out.update({
            "ref_cycle_ties_apex_llr": float(wrong.tie.mean()),
            "median_llr_deficit_at_ref": float((wrong.llr_apex - wrong.llr_ref).median()),
            "median_ions_present_apex_ref": [float(wrong.n_apex.median()), float(wrong.n_ref.median())],
            "median_top6_present_apex_ref": [float(wrong.n6_apex.median()), float(wrong.n6_ref.median())],
            "ref_more_intense": float((wrong.int_ref > wrong.int_apex).mean()),
            "median_log10_intensity_ratio_ref_over_apex": float(np.log10((wrong.int_ref + 1) / (wrong.int_apex + 1)).median()),
            "median_coelution_apex_ref": [float(wrong.cor_apex.median()), float(wrong.cor_ref.median())],
            "apex_earlier_than_ref": float((wrong.offset_cycles < 0).mean()),
            "median_abs_offset_cycles": float(wrong.offset_cycles.abs().median()),
        })
    ins = t[t.inside]
    alt = {}
    for col in [c for c in t.columns if c.startswith("agree_") and c != "agree_presence_llr"]:
        alt[col[len("agree_"):]] = {"rescued": int((~ins.same & ins[col]).sum()),
                                    "lost": int((ins.same & ~ins[col]).sum())}
    out["alternative_rules_inside_span"] = alt
    return out


def main():
    dqdir, cqdir, fin, rep = sys.argv[1:5]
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
        reported = set(a.loc[a.filename == run, "key"])
        t = run_rows(path, os.path.join(cqdir, "dia_pass2", f"{run}.parquet"), ref, reported)
        t["run"] = run
        print(run, json.dumps(summary(t)), flush=True)
        tables.append(t)
    t = pd.concat(tables)
    for name, sub in [("all", t), ("reported", t[t.reported]), ("missed", t[~t.reported])]:
        print(name, json.dumps(summary(sub)), flush=True)


if __name__ == "__main__":
    main()
