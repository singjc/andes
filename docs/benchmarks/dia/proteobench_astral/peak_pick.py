"""peak_pick.py <quant dir> <andes dia_quant.parquet> <diann report.parquet> [half_cycles]: why pass 2
scores a different peak than DIA-NN for the precursors DIA-NN reports at 1 % (key: stripped sequence,
oxidations, charge).

Pass 2 traces a nominee over the cycles of its isolation window within `half_cycles` (default 36,
HALF_CYCLES in pass2.rs) of its calibrated predicted RT and takes the cycle with the highest
fragment-presence LLR as its apex (p2_rtstar). The calibrated RT is p2_rtstar -/+ p2_rterr; the
sign is taken from the nominee table's pred_rt for the run's own nominees, and for transferred
rows the classification uses the candidate that puts the DIA-NN RT nearest the span (so 'outside'
is a lower bound). The cycle time is the median (quant_rt_hi - quant_rt_lo) / (2 x QUANT_HALF).

Per DIA-NN precursor with a pass-2 row:
  same     andes apex within 2 cycles of the DIA-NN RT
  outside  DIA-NN RT outside the traced span: the true peak was never looked at
  inside   DIA-NN RT inside the span, andes took another cycle
split by whether andes reports the precursor in the run."""
import glob, os, sys, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes

COLS = ["decoy", "peptide", "charge", "p2_llr", "p2_rtstar", "p2_rterr", "quant_rt_lo", "quant_rt_hi"]
# Quantity window half width in cycles, from the search log ("window apex +- 2 cycles").
QUANT_HALF = 2


def main():
    qdir, fin, rep = sys.argv[1:4]
    half = int(sys.argv[4]) if len(sys.argv) > 4 else 36
    a = pq.read_table(fin).to_pandas()
    a["key"] = key_of_andes(a)
    dn = pq.read_table(rep, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence",
                                     "Precursor.Charge", "RT", "Precursor.Quantity"]).to_pandas()
    dn = dn[dn["Q.Value"] <= 0.01]
    dn["key"] = (dn["Stripped.Sequence"] + "/" + dn["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/"
                 + dn["Precursor.Charge"].astype(str))
    out = []
    for path in sorted(glob.glob(os.path.join(qdir, "dia_pass2", "*.parquet"))):
        run = os.path.basename(path)[: -len(".parquet")]
        d = dn[dn.Run == run].drop_duplicates("key").set_index("key")
        if d.empty:
            continue
        own = pq.read_table(path, columns=COLS).to_pandas()
        own["src"] = "own"
        nom = pq.read_table(os.path.join(qdir, "dia_pass2", "nominees", f"{run}.parquet"),
                            columns=["decoy", "peptide", "charge", "pred_rt"]).to_pandas()
        own = own.merge(nom.drop_duplicates(["decoy", "peptide", "charge"]), on=["decoy", "peptide", "charge"], how="left")
        parts = [own]
        xp = os.path.join(qdir, "dia_pass2", "xfer", f"{run}.parquet")
        if os.path.exists(xp):
            x = pq.read_table(xp, columns=COLS).to_pandas()
            x["src"] = "xfer"
            x["pred_rt"] = np.nan
            parts.append(x)
        c = pd.concat(parts, ignore_index=True)
        c = c[~c.decoy].copy()
        c["key"] = key_of_andes(c)
        c = c.sort_values(["src", "p2_llr"], ascending=[True, False]).drop_duplicates("key").set_index("key")
        cyc_rows = c[c.quant_rt_lo.notna() & (c.quant_rt_hi > c.quant_rt_lo)]
        cycle = float(np.median(cyc_rows.quant_rt_hi - cyc_rows.quant_rt_lo)) / (2 * QUANT_HALF)
        j = d.join(c[["src", "p2_llr", "p2_rtstar", "p2_rterr", "pred_rt"]], how="inner")
        lo, hi = j.p2_rtstar - j.p2_rterr, j.p2_rtstar + j.p2_rterr
        known = j.pred_rt.notna()
        rt_cal = np.where((lo - j.pred_rt).abs() <= (hi - j.pred_rt).abs(), lo, hi)
        span = half * cycle
        d_known = (j.RT - rt_cal).abs()
        d_best = np.minimum((j.RT - lo).abs(), (j.RT - hi).abs())
        dist = np.where(known, d_known, d_best)
        same = (j.RT - j.p2_rtstar).abs() <= 2 * cycle
        j["cls"] = np.where(same, "same", np.where(dist > span, "outside", "inside"))
        j["rep"] = np.where(j.index.isin(set(a.key[a.filename == run])), "reported", "missed")
        j["dist_spans"] = dist / span
        j["rt_err"] = np.where(known, j.RT - rt_cal, np.nan)
        j["cycle"] = cycle
        j["run"] = run
        out.append(j)
        print(f"{run[-14:]}: cycle {cycle * 60:.2f} s, traced span +-{span:.2f} min ({half} cycles)")
    j = pd.concat(out)
    print("\nDIA-NN 1 % precursors with a pass-2 row, peak class by andes outcome (share of rows)")
    print(pd.crosstab(j.rep, j.cls, normalize="index").round(3).to_string())
    print(pd.crosstab(j.rep, j.cls).to_string())
    print("\nmissed, by source:")
    m = j[j.rep == "missed"]
    print(pd.crosstab(m.src, m.cls, normalize="index").round(3).to_string())
    print("\nDIA-NN RT - calibrated andes RT (own nominees), min: robust SD and share beyond the span")
    for name, s in (("reported", j[(j.rep == "reported")]), ("missed", m)):
        e = s.rt_err.dropna()
        sd = 1.4826 * (e - e.median()).abs().median()
        print(f"  {name}: n {len(e)} median {e.median():+.3f} robust SD {sd:.3f} "
              f"|e| q90 {e.abs().quantile(0.9):.3f} q99 {e.abs().quantile(0.99):.3f}; beyond span {(s.dist_spans > 1).mean():.3f}")
    print("\nmissed 'inside': andes apex - DIA-NN RT in cycles, quantiles")
    ins = m[m.cls == "inside"]
    dc = (ins.p2_rtstar - ins.RT) / ins.cycle
    print("  " + " ".join(f"{p}:{dc.quantile(p):+.1f}" for p in (0.05, 0.25, 0.5, 0.75, 0.95)))
    print("  |andes apex - DIA-NN RT| <= 5 cycles: %.3f, > 15 cycles: %.3f" % ((dc.abs() <= 5).mean(), (dc.abs() > 15).mean()))
    k = ins.rt_err.notna()
    print("  own nominees: DIA-NN RT nearer the calibrated RT than the andes apex: %.3f (n %d)" % (
        (ins.rt_err[k].abs() < ins.p2_rterr[k]).mean(), int(k.sum())))


if __name__ == "__main__":
    main()
