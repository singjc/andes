"""same_peak.py <quant dir> <finalize dir> <base> <andes dia_quant.parquet> <diann report.parquet>: the
DIA-NN 1 % precursors on which andes scores the same peak as DIA-NN (apex within 2 cycles of the
DIA-NN RT) but does not report: their raw Percolator q, and how their pass-2 and joint-model features
compare with the reported same-peak precursors and with decoys in a bounded intensity range.
Raw Percolator q is not the class-wise precursor q used by finalize; use report_loss.py for that.

Invalid Percolator joins fail instead of silently skipping runs. Feature comparison uses medians
within DIA-NN intensity fifths 0-1 (lowest two), and AUC against decoys whose p2_logI is between
the tenth and ninetieth percentiles of those reference rows. This is not exact intensity matching
or a causal feature ablation. AUC 0.5 means no separation in this selected comparison."""
import glob, os, sys, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes

QUANT_HALF = 2
FEATS = ["p2_llr", "p2_z", "p2_gap", "p2_n6", "p2_nall", "p2_expl", "p2_angle", "p2_cor", "p2_cor6", "p2_apex",
         "p2_logI", "p2_width", "p2_rterr", "p2_ms1_log", "p2_ms1_corr", "p2_ms1_iso", "dia_jf_llr", "dia_jf_det",
         "dia_jf_pcorr", "dia_jf_cor", "p2_shared"]
QBINS = [0, 0.01, 0.05, 0.2, 0.5, 1.01]


def auc(pos, neg):
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    pos, neg = pos[np.isfinite(pos)], neg[np.isfinite(neg)]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    r = pd.Series(np.concatenate([pos, neg])).rank().to_numpy()
    return (r[: len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def main():
    qdir, fdir, base, fin, rep = sys.argv[1:6]
    a = pq.read_table(fin).to_pandas()
    a["key"] = key_of_andes(a)
    dn_path = rep
    rows, decs = [], []
    for path in sorted(glob.glob(os.path.join(qdir, "dia_pass2", "xfer", "*.parquet"))):
        run = os.path.basename(path)[: -len(".parquet")]
        cols = ["spec_id", "decoy", "peptide", "charge", "quant_rt_lo", "quant_rt_hi", "p2_rtstar"] + FEATS
        schema = pq.read_schema(path).names
        c = pq.read_table(path, columns=[x for x in cols if x in schema]).to_pandas()
        c["key"] = key_of_andes(c)
        dn = pq.read_table(dn_path, filters=[("Run", "=", run)], columns=["Run", "Q.Value", "Stripped.Sequence",
                                                                      "Modified.Sequence", "Precursor.Charge", "RT",
                                                                      "Precursor.Quantity"]).to_pandas()
        dn = dn[dn["Q.Value"] <= 0.01]
        dn["key"] = (dn["Stripped.Sequence"] + "/" + dn["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/"
                     + dn["Precursor.Charge"].astype(str))
        p = pd.read_csv(os.path.join(fdir, f"{base}.{run}.percolator.target.psms.txt"), sep="\t",
                        usecols=["PSMId", "q-value"], dtype=str, index_col=False)
        p["q-value"] = pd.to_numeric(p["q-value"])
        pdc = pd.read_csv(os.path.join(fdir, f"{base}.{run}.percolator.decoy.psms.txt"), sep="\t",
                          usecols=["PSMId", "score"], dtype=str, index_col=False)
        pdc["score"] = pd.to_numeric(pdc["score"])
        n0 = len(p)
        c = c.merge(p, left_on="spec_id", right_on="PSMId", how="left", validate="one_to_one")
        if c["q-value"].notna().sum() != n0:
            raise ValueError(f"{run}: Percolator ids do not join")
        cyc = c[c.quant_rt_lo.notna() & (c.quant_rt_hi > c.quant_rt_lo)]
        cycle = float(np.median(cyc.quant_rt_hi - cyc.quant_rt_lo)) / (2 * QUANT_HALF)
        t = c[~c.decoy].sort_values("q-value").drop_duplicates("key").set_index("key")
        d = dn[dn.Run == run].drop_duplicates("key").set_index("key")
        d["quint"] = pd.qcut(np.log2(d["Precursor.Quantity"].clip(lower=1)), 5, labels=False)
        j = d.join(t, how="inner")
        j["same"] = (j.RT - j.p2_rtstar).abs() <= 2 * cycle
        j["rep"] = j.index.isin(set(a.key[a.filename == run]))
        j["run"] = run
        rows.append(j)
        dd = c[c.decoy].merge(pdc, left_on="spec_id", right_on="PSMId", how="inner")
        dd = dd.sort_values("score", ascending=False).drop_duplicates("key")
        decs.append(dd)
        print(f"{run[-14:]}: cycle {cycle * 60:.2f} s, DIA-NN {len(d)}, with a row {len(j)}")
    j = pd.concat(rows)
    dec = pd.concat(decs)
    s = j[j.same]
    s = s.assign(grp=np.where(s.rep, "reported", "missed"))
    print("\nsame-peak DIA-NN precursors: raw Percolator q of the missed ones, share per DIA-NN intensity fifth")
    m = s[~s.rep]
    print(pd.crosstab(m.quint, pd.cut(m["q-value"], QBINS), normalize="index").round(3).to_string())
    print(f"missed same-peak rows {len(m)}, reported same-peak rows {int(s.rep.sum())}")
    low = s[s.quint <= 1]
    lo_i, hi_i = low.p2_logI.quantile([0.1, 0.9])
    dlow = dec[(dec.p2_logI >= lo_i) & (dec.p2_logI <= hi_i)]
    print(f"\nlowest two DIA-NN fifths, same peak: medians (missed | reported | decoys in bounded p2_logI range "
          f"{lo_i:.2f}-{hi_i:.2f}) and AUC against those decoys (missed | reported)")
    for f in FEATS:
        if f not in s:
            continue
        mm, rr, dv = low[~low.rep][f], low[low.rep][f], dlow[f]
        print(f"  {f:14s} {mm.median():8.3f} | {rr.median():8.3f} | {dv.median():8.3f}   AUC {auc(mm, dv):.3f} | {auc(rr, dv):.3f}")


if __name__ == "__main__":
    main()
