"""id_q.py <quant dir> <finalize dir> <base> <diann report.parquet>: the finalize q-value of the
precursors DIA-NN reports at 1 % run-level FDR, from the per-run Percolator target table (best row
per precursor; key: stripped sequence, oxidations, charge, as error_budget.py). Shows how far the
DIA-NN-only precursors sit from the 1 % cut, by DIA-NN intensity quintile, and the andes count at
looser cuts for scale (the cut is not an FDR claim)."""
import glob, os, sys, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes
from percolator import read_leading_columns

BINS = [0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.01]


def main():
    qdir, fdir, base, rep = sys.argv[1:5]
    dn = pq.read_table(rep, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence",
                                     "Precursor.Charge", "Precursor.Quantity"]).to_pandas()
    dn = dn[dn["Q.Value"] <= 0.01]
    dn["key"] = (dn["Stripped.Sequence"] + "/" + dn["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/"
                 + dn["Precursor.Charge"].astype(str))
    out = []
    for path in sorted(glob.glob(os.path.join(qdir, "dia_pass2", "xfer", "*.parquet"))):
        run = os.path.basename(path)[: -len(".parquet")]
        m = pq.read_table(path, columns=["spec_id", "decoy", "peptide", "charge"]).to_pandas()
        m = m[~m.decoy]
        m["key"] = key_of_andes(m)
        pt = os.path.join(fdir, f"{base}.{run}.percolator.target.psms.txt")
        p = pd.read_csv(pt, sep="\t", usecols=[0, 2, 3], names=["PSMId", "score", "q-value"],
                        header=0, dtype=str, index_col=False)
        p["score"] = pd.to_numeric(p["score"])
        p["q-value"] = pd.to_numeric(p["q-value"])
        if p.empty:
            print(f"{run[-12:]}: empty Percolator target table, skipped")
            continue
        n_p = len(p)
        p = p.merge(m[["spec_id", "key"]], left_on="PSMId", right_on="spec_id", how="inner")
        if len(p) < n_p // 2:
            print(f"{run[-12:]}: only {len(p)} of {n_p} Percolator rows matched a pass-2 spec_id; skipped")
            continue
        p = p.sort_values("q-value").drop_duplicates("key").set_index("key")
        d = dn[dn.Run == run].drop_duplicates("key").set_index("key")
        d["quint"] = pd.qcut(np.log2(d["Precursor.Quantity"].clip(lower=1)), 5, labels=False)
        d = d.join(p[["q-value"]], how="left")
        d["bin"] = pd.cut(d["q-value"], BINS, right=True, labels=[f"<={b}" for b in BINS[1:]]).astype(object)
        d["run"] = run
        out.append(d)
        at = {t: int((p["q-value"] <= t).sum()) for t in (0.01, 0.02, 0.05, 0.1)}
        print(f"{run[-12:]}: andes precursors at q <= .01/.02/.05/.1: {at[0.01]}/{at[0.02]}/{at[0.05]}/{at[0.1]}; "
              f"DIA-NN {len(d)}, scored by andes {int(d['q-value'].notna().sum())}")
    d = pd.concat(out)
    print("\nDIA-NN precursors by andes finalize q (columns; 'none' = no andes row), share per DIA-NN quintile")
    d["bin"] = d["bin"].where(d["q-value"].notna(), "none")
    t = pd.crosstab(d.quint, d.bin, normalize="index").round(3)
    print(t.to_string())
    print("all: " + pd.Series(d.bin).value_counts(normalize=True).round(3).to_string().replace("\n", " | "))


if __name__ == "__main__":
    main()
