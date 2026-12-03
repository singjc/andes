"""id_gap.py <quant dir> <andes dia_quant.parquet> <diann report.parquet>: where andes loses the
precursors DIA-NN reports at 1 % run-level FDR (key: stripped sequence, oxidations, charge).

Per run, each DIA-NN precursor falls in one class:
  reported   andes reports it in the run (identified or transfer)
  no-cand    no pass-2 target candidate in the run (library, digestion, mods or the pass-1 screen)
  cand       a pass-2 target candidate exists but andes does not report it
For "cand", a target-decoy q on the pass-2 llr (p2_llr) within the run is a proxy for the final score,
and the DIA-NN apex RT against the andes quantity window says whether andes looked at the same peak.
Rows are also split by DIA-NN intensity quintile (Precursor.Quantity, within the run)."""
import glob, os, sys, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes
from ion_arms import species

P2 = ["decoy", "peptide", "charge", "proteins", "p2_llr", "p2_rterr", "p2_width", "p2_n6", "p2_ms1_corr",
      "quant_rt_lo", "quant_rt_hi"]


def proxy_q(c):
    c = c.sort_values("p2_llr", ascending=False)
    t = (~c.decoy).cumsum()
    d = c.decoy.cumsum()
    q = (d / t.clip(lower=1)).iloc[::-1].cummin().iloc[::-1]
    return q.reindex(c.index)


def main():
    qdir, fin, rep = sys.argv[1:4]
    a = pq.read_table(fin).to_pandas()
    a["key"] = key_of_andes(a)
    dn = pq.read_table(rep, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence",
                                     "Precursor.Charge", "Protein.Names", "RT", "Precursor.Quantity"]).to_pandas()
    dn = dn[dn["Q.Value"] <= 0.01]
    dn["key"] = (dn["Stripped.Sequence"] + "/" + dn["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/"
                 + dn["Precursor.Charge"].astype(str))
    dn["species"] = dn["Protein.Names"].astype(str).map(species)
    rows = []
    for path in sorted(glob.glob(os.path.join(qdir, "dia_pass2", "*.parquet"))):
        run = os.path.basename(path)[: -len(".parquet")]
        d = dn[dn.Run == run].drop_duplicates("key").set_index("key")
        if d.empty:
            continue
        c = pq.read_table(path, columns=P2).to_pandas()
        c["q"] = proxy_q(c)
        c["src"] = "own"
        xp = os.path.join(qdir, "dia_pass2", "xfer", os.path.basename(path))
        if os.path.exists(xp):
            x = pq.read_table(xp, columns=P2).to_pandas()
            x["q"] = proxy_q(x)
            x["src"] = "xfer"
            c = pd.concat([c, x], ignore_index=True)
        c = c[~c.decoy].copy()
        c["key"] = key_of_andes(c)
        c = c.sort_values(["src", "p2_llr"], ascending=[True, False]).drop_duplicates("key").set_index("key")
        rep_keys = set(a.key[a.filename == run])
        d["cls"] = np.where(d.index.isin(rep_keys), "reported", np.where(d.index.isin(c.index), "cand", "no-cand"))
        stripped = set(c.index.str.split("/").str[0])
        d["seq_any_charge"] = d["Stripped.Sequence"].isin(stripped)
        d["quint"] = pd.qcut(np.log2(d["Precursor.Quantity"].clip(lower=1)), 5, labels=False)
        j = d.join(c[["src", "q", "p2_llr", "p2_rterr", "p2_width", "p2_n6", "quant_rt_lo", "quant_rt_hi"]], how="left")
        j["run"] = run
        rows.append(j)
        n_and = len(rep_keys)
        print(f"{run[-12:]}: DIA-NN {len(d)} andes {n_and} both {int((d.cls == 'reported').sum())} "
              f"andes-only {len(rep_keys - set(d.index))}; DIA-NN-only: cand {int((d.cls == 'cand').sum())} "
              f"no-cand {int((d.cls == 'no-cand').sum())}")
    j = pd.concat(rows)
    print("\nshare of DIA-NN precursors by class and DIA-NN intensity quintile (0 = lowest), all runs")
    print(pd.crosstab(j.quint, j.cls, normalize="index").round(3).to_string())
    print("\nby species")
    print(pd.crosstab(j.species, j.cls, normalize="index").round(3).to_string())
    nc = j[j.cls == "no-cand"]
    rp = j[j.cls == "reported"]
    s = j["Stripped.Sequence"]
    j["len"] = s.str.len()
    j["mc"] = s.str[:-1].str.count(r"[KR](?!P)")
    j["nterm_ac"] = j["Modified.Sequence"].str.contains("UniMod:1\\)", regex=True)
    j["other_mod"] = j["Modified.Sequence"].str.replace(r"\(UniMod:(4|35|1)\)", "", regex=True).str.contains("UniMod")
    print(f"\n'no-cand' rows {len(nc)}: same sequence at another charge among the candidates "
          f"{nc.seq_any_charge.mean():.3f}")
    for col in ("Precursor.Charge", "mc", "nterm_ac", "other_mod"):
        print(f"  {col}: " + pd.crosstab(j[col], j.cls, normalize="columns").round(3).to_string().replace("\n", " | "))
    print("  length quantiles (no-cand | reported): " + " ".join(
        f"{p}:{j.len[j.cls == 'no-cand'].quantile(p):.0f}|{j.len[j.cls == 'reported'].quantile(p):.0f}" for p in (0.05, 0.5, 0.95)))
    print("  no-cand examples: " + ", ".join(nc["Modified.Sequence"].head(12) + "/" + nc["Precursor.Charge"].astype(str).head(12)))
    cand = j[j.cls == "cand"]
    print("\n'cand' by source (own pool nominee or transferred from another run):")
    print(pd.crosstab(cand.quint, cand.src).to_string())
    print("'reported' by source:")
    print(j[j.cls == "reported"].src.value_counts(dropna=False).to_string())
    print(f"\n'cand' rows {len(cand)}: pass-2 proxy q quantiles "
          + " ".join(f"{p:.2f}:{cand.q.quantile(p):.3f}" for p in (0.1, 0.25, 0.5, 0.75, 0.9)))
    for t in (0.01, 0.05, 0.1, 0.2):
        print(f"  proxy q <= {t}: {(cand.q <= t).mean():.3f}")
    rep_rows = j[j.cls == "reported"]
    print(f"'reported' rows: proxy q median {rep_rows.q.median():.4f}, share <= 0.01 {(rep_rows.q <= 0.01).mean():.3f}")
    scale = 60.0 if j.quant_rt_hi.median() > 3 * j.RT.median() else 1.0
    for name, s in (("cand", cand), ("reported", rep_rows)):
        ok = s.quant_rt_lo.notna()
        inside = ((s.RT * scale >= s.quant_rt_lo) & (s.RT * scale <= s.quant_rt_hi))[ok]
        mid = ((s.quant_rt_lo + s.quant_rt_hi) / 2 / scale - s.RT)[ok]
        print(f"{name}: DIA-NN RT inside the andes window {inside.mean():.3f}; |andes window centre - DIA-NN RT| "
              f"median {mid.abs().median():.3f} min, share > 0.2 min {(mid.abs() > 0.2).mean():.3f} (RT scale x{scale:g})")
    for col in ("p2_llr", "p2_rterr", "p2_width", "p2_n6"):
        print(f"  {col}: cand median {cand[col].median():.3f} | reported median {rep_rows[col].median():.3f}")
    print("\n'cand' by quintile: share with window holding the DIA-NN RT, share with proxy q <= 0.05")
    for qn, s in cand.groupby("quint"):
        ok = s.quant_rt_lo.notna()
        inside = ((s.RT * scale >= s.quant_rt_lo) & (s.RT * scale <= s.quant_rt_hi))[ok].mean()
        print(f"  q{qn}: n {len(s)} inside {inside:.3f} q<=.05 {(s.q <= 0.05).mean():.3f}")


if __name__ == "__main__":
    main()
