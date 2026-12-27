"""Where in the acquisition space do the D8a precursors andes never scores sit?

Takes DIA-NN's report and one andes PSM table, keys both on (stripped sequence, charge) as the
other D8a diagnostics do, and compares the never-scored group against the shared group over the
acquisition axes DIA-NN reports: precursor m/z, ion mobility and retention time. A nomination hole
that follows an axis (a window edge, a mobility extreme, the ends of the gradient) points somewhere
other than retrieval depth; a hole spread evenly over all three does not.

Usage: d8a_axes.py DIANN_REPORT.parquet ANDES.percolator.target.psms.txt
"""
import re
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

diann, andes = sys.argv[1], sys.argv[2]
want = ["Stripped.Sequence", "Precursor.Charge", "Q.Value", "Precursor.Mz", "RT"]
# DIA-NN names its mobility column differently between versions, so read whichever one is present.
schema = pq.ParquetFile(diann).schema_arrow.names
mobility = [c for c in ("IM", "Ion.Mobility", "Predicted.IM") if c in schema][:1]
d = pd.read_parquet(diann, columns=want + mobility)
d = d[d["Q.Value"] <= 0.01].copy()
d["key"] = list(zip(d["Stripped.Sequence"], d["Precursor.Charge"]))
d = d.drop_duplicates("key")

# `index_col=False` keeps the columns aligned on rows that name two proteins, and the charge is
# forced to an integer so the keys of both sides match.
a = pd.read_csv(
    andes, sep="\t", usecols=["charge", "q-value", "peptide"], index_col=False
)
a["charge"] = pd.to_numeric(a["charge"], errors="coerce")
a = a.dropna(subset=["charge", "peptide"])
a["charge"] = a["charge"].astype(int)
# andes writes a modification as `C+57.02146`, not as a bracket tag, so dropping only `[...]`
# left the mass inside the sequence and every modified peptide failed to match DIA-NN. Keep the
# residues and nothing else.
strip = lambda p: re.sub(r"[^A-Z]", "", re.sub(r"^[A-Z-]\.|\.[A-Z-]$", "", p))
a["key"] = list(zip(a["peptide"].map(strip), a["charge"]))
best = a.groupby("key")["q-value"].min()
ident = set(best[best <= 0.01].index)
scored = set(best.index)
if not scored or not any(k in set(d["key"]) for k in list(scored)[:5000]):
    raise SystemExit(f"{andes}: the keys do not match DIA-NN, so the columns are misread")


def group(k):
    if k in ident:
        return "shared"
    return "scored only" if k in scored else "never scored"


d["grp"] = [group(k) for k in d["key"]]
axes = [c for c in ["Precursor.Mz", *mobility, "RT"] if c in d.columns]
print(d.groupby("grp").size().to_string(), "\n")
for ax in axes:
    q = d.groupby("grp")[ax].describe(percentiles=[0.1, 0.5, 0.9])
    print(f"== {ax}\n{q[['count', 'mean', '10%', '50%', '90%']].to_string()}\n")
    edges = np.quantile(d[ax].dropna(), np.linspace(0, 1, 11))
    b = pd.cut(d[ax], np.unique(edges), include_lowest=True, labels=False)
    share = d.assign(b=b).groupby("b")["grp"].value_counts(normalize=True).unstack()
    print(f"share of each {ax} decile by group\n{share.round(3).to_string()}\n")
