"""Replay actual class-wise reporting q-values and account for reference misses.

Usage: report_loss.py QUANT_DIR FINAL_DIR BASE DIANN_REPORT

Raw Percolator q-values are not the q-values used by andes study finalization.
Replay qvalue.rs within own/transfer classes from saved scores, with one best
score per exact peptide and charge, full score-tie groups, (D+1)/T and monotone
q-values. Verify the predicted reported exact keys against the finalized table
before analyzing DIA-NN references. No cutoffs or production results change.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from error_budget import key_of_andes

CUTOFF = 0.01
QUANT_HALF_CYCLES = 2
QBINS = [0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.01]


def precursor_q(rows):
    """Mirror qvalue.rs::precursor_q_values and curve_at on one class."""
    out = pd.Series(np.nan, index=rows.index, dtype=float)
    scored = rows[rows.score.notna()]
    if scored.empty:
        return out
    best = scored.sort_values("score", ascending=False, kind="stable").drop_duplicates(["peptide", "charge"])
    counts = best.groupby("score").decoy.agg(["sum", "count"]).sort_index(ascending=False)
    target = (counts["count"] - counts["sum"]).cumsum()
    decoy = counts["sum"].cumsum()
    fdr = ((decoy + 1) / target.clip(lower=1)).clip(upper=1).to_numpy()
    q = np.minimum.accumulate(fdr[::-1])[::-1]
    scores = counts.index.to_numpy()
    where = np.searchsorted(-scores, -scored.score.to_numpy(), side="right") - 1
    got = np.where(where >= 0, q[where.clip(min=0)], 1.0)
    out.loc[scored.index] = got
    return out


def replay_run(path, fdir, base, run, final):
    cols = ["spec_id", "decoy", "peptide", "charge", "xfer", "p2_rtstar", "p2_logI", "p2_n6", "p2_cor",
            "p2_ms1_log", "p2_ms1_corr", "quant_frag", "quant_ms1", "quant_rt_lo", "quant_rt_hi"]
    c = pq.read_table(path, columns=cols).to_pandas()
    scores = []
    for label in ["target", "decoy"]:
        name = os.path.join(fdir, f"{base}.{run}.percolator.{label}.psms.txt")
        p = pd.read_csv(name, sep="\t", usecols=["PSMId", "score", "q-value"], index_col=False,
                        dtype={"PSMId": str, "score": float, "q-value": float})
        p = p.rename(columns={"PSMId": "spec_id", "q-value": "raw_q"})
        if p.spec_id.duplicated().any():
            raise ValueError(f"Duplicate scored ids in {name}")
        p["result_decoy"] = label == "decoy"
        scores.append(p)
    p = pd.concat(scores, ignore_index=True)
    c = c.merge(p, on="spec_id", how="left", validate="one_to_one", indicator=True)
    n_joined = int((c._merge == "both").sum())
    if n_joined != len(p):
        raise ValueError(f"Incomplete Percolator join {run}: {n_joined}/{len(p)} scored rows")
    if not (c.loc[c.score.notna(), "decoy"] == c.loc[c.score.notna(), "result_decoy"]).all():
        raise ValueError(f"Target/decoy mismatch in joined rows for {run}")
    c["pooled_q"] = precursor_q(c)
    c["reported_q"] = np.nan
    for _, group in c.groupby(c.xfer > 0.5):
        c.loc[group.index, "reported_q"] = precursor_q(group)
    predicted = c[(~c.decoy) & (c.reported_q <= CUTOFF)]
    predicted_keys = set(zip(predicted.peptide, predicted.charge))
    actual = final[final.filename == run]
    actual_keys = set(zip(actual.peptide, actual.charge))
    missing = actual_keys - predicted_keys
    excess = predicted_keys - actual_keys
    print(f"{run[-14:]}: scored rows joined {n_joined}/{len(p)}, unscored candidates {int(c.score.isna().sum())}; "
          f"class-q replay {len(predicted_keys)}, final {len(actual_keys)}, mismatch missing/excess {len(missing)}/{len(excess)}", flush=True)
    if missing or excess:
        raise ValueError(f"Class-wise q replay does not reproduce final output for {run}")
    target = c[~c.decoy].copy()
    target["key"] = key_of_andes(target)
    target["reported"] = target.key.isin(key_of_andes(actual))
    cycle = (target.quant_rt_hi - target.quant_rt_lo).dropna()
    cycle = float(cycle[cycle > 0].median()) / (2 * QUANT_HALF_CYCLES)
    return target, cycle


def main():
    qdir, fdir, base, rep = sys.argv[1:5]
    final = pq.read_table(os.path.join(fdir, f"{base}.dia_quant.parquet"), columns=["filename", "peptide", "charge"]).to_pandas()
    rows = []
    paths = sorted(glob.glob(os.path.join(qdir, "dia_pass2", "xfer", "*.parquet")))
    if not paths:
        raise ValueError(f"No transferred pass-2 tables in {qdir}")
    for path in paths:
        run = os.path.basename(path)[:-8]
        c, cycle = replay_run(path, fdir, base, run, final)
        c = c.sort_values(["reported_q", "xfer", "spec_id"], kind="stable").drop_duplicates("key").set_index("key")
        d = pq.read_table(rep, filters=[("Run", "=", run)], columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge", "RT", "Precursor.Quantity"]).to_pandas()
        d = d[d["Q.Value"] <= CUTOFF].copy()
        d["key"] = d["Stripped.Sequence"] + "/" + d["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/" + d["Precursor.Charge"].astype(str)
        d = d.drop_duplicates("key").set_index("key")
        if d.empty:
            raise ValueError(f"No 1% reference rows for {run}")
        d["quint"] = pd.qcut(np.log2(d["Precursor.Quantity"].clip(lower=1)), 5, labels=False)
        j = d.join(c, how="left")
        j["reported"] = j.reported.eq(True)
        j["same"] = (j.p2_rtstar - j.RT).abs() <= 2 * cycle
        j["run"] = run
        j["reason"] = np.select([j.reported, j.spec_id.isna(), j.score.isna(), j.reported_q > CUTOFF],
                                  ["reported", "no_candidate", "unscored_candidate", "class_q_above_1pct"], default="unexplained")
        if (j.reason == "unexplained").any():
            raise ValueError(f"Unexplained report losses in {run}")
        rows.append(j)
    j = pd.concat(rows)
    print(f"\nAll {len(rows)} runs: reference outcomes")
    print(pd.crosstab(j.quint, j.reason).to_string())
    print("all: " + j.reason.value_counts().to_string().replace("\n", " | "))
    missed = j[(~j.reported) & j.same].copy()
    missed["q_bin"] = pd.cut(missed.reported_q, QBINS, include_lowest=True)
    print(f"\nSame-peak reference misses n={len(missed)}: actual class-wise q, share by reference intensity fifth")
    print(pd.crosstab(missed.quint, missed.q_bin, normalize="index").round(4).to_string())
    print("class-q all: " + missed.q_bin.value_counts().to_string().replace("\n", " | "))
    print(f"\nSame-peak misses with raw Percolator q<=1%: {int((missed.raw_q <= CUTOFF).sum())}/{len(missed)}; "
          f"with pooled precursor q<=1%: {int((missed.pooled_q <= CUTOFF).sum())}/{len(missed)}; "
          f"with actual class-wise q<=1%: {int((missed.reported_q <= CUTOFF).sum())}/{len(missed)}")
    print(pd.crosstab(missed.xfer > 0.5, missed.raw_q <= CUTOFF).to_string())
    for name, group in [("same_peak_missed", missed), ("same_peak_reported", j[j.same & j.reported])]:
        low = group[group.quint <= 1]
        print(f"\n{name} low two reference fifths n={len(low)}")
        for feature in ["p2_logI", "p2_n6", "p2_cor", "p2_ms1_log", "p2_ms1_corr"]:
            print(f"  {feature}: median {low[feature].median():.4f}")


if __name__ == "__main__":
    main()
