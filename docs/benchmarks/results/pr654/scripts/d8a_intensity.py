"""Are the D8a precursors andes drops the dim ones?

andes scores each diaPASEF frame on its own: one spectrum is one frame, one isolation window and
one mobility slice, summed over the mobility scans of that slice only. DIA-NN instead reads a
fragment trace across the cycles of the elution peak. If that difference is what costs andes the
34,684 precursors it scores and ranks near q = 1, then those precursors should be DIA-NN's dim
ones, because a dim precursor's fragments do not rise above the noise of a single frame.

This prints DIA-NN's own intensity and peak-width columns for three groups of its 1 % q
precursors: the ones andes also keeps at 1 % q (shared), the ones andes scores and drops, and the
ones that never appear in andes's PSM table at all.

Usage: d8a_intensity.py DIANN_REPORT.parquet ANDES.percolator.target.psms.txt
"""
import re
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

diann, andes = sys.argv[1], sys.argv[2]

cols = ["Stripped.Sequence", "Precursor.Charge", "Q.Value"]
extra = [
    "Precursor.Quantity",
    "Precursor.Normalised",
    "Ms1.Area",
    "Ms1.Translated",
    "FWHM",
    "RT.Start",
    "RT.Stop",
    "Precursor.Mz",
]
have = set(pq.ParquetFile(diann).schema.names)
cols += [c for c in extra if c in have]
d = pd.read_parquet(diann, columns=cols)
d = d[d["Q.Value"] <= 0.01].copy()
d["key"] = list(zip(d["Stripped.Sequence"], d["Precursor.Charge"]))
d = d.loc[d.groupby("key")["Q.Value"].idxmin()]
print(f"DIA-NN precursors at 1 % q: {len(d):,}")

# `index_col=False` keeps the columns aligned on rows that name two proteins; the residues are
# kept without the `+57.02146` mass tags andes writes for modifications.
a = pd.read_csv(andes, sep="\t", usecols=["charge", "q-value", "peptide"], index_col=False)
a["charge"] = pd.to_numeric(a["charge"], errors="coerce")
a = a.dropna(subset=["charge", "peptide"])
a["charge"] = a["charge"].astype(int)
strip = lambda p: re.sub(r"[^A-Z]", "", re.sub(r"^[A-Z-]\.|\.[A-Z-]$", "", p))
a["key"] = list(zip(a["peptide"].map(strip), a["charge"]))
best = a.groupby("key")["q-value"].min()
if not set(best.index) & set(d["key"]):
    raise SystemExit(f"{andes}: the keys do not match DIA-NN, so the columns are misread")

bq = d["key"].map(best)
d["grp"] = np.where(bq.isna(), "never scored", np.where(bq <= 0.01, "shared", "scored only"))
print(d["grp"].value_counts().to_string(), "\n")

if {"RT.Start", "RT.Stop"} <= set(d.columns):
    d["peak_width_s"] = (d["RT.Stop"] - d["RT.Start"]) * 60.0
num = [c for c in d.columns if c not in {"key", "grp", "Stripped.Sequence"}]
num = [c for c in num if pd.api.types.is_numeric_dtype(d[c])]

print("== medians by group")
print(d.groupby("grp")[num].median().T.to_string(float_format=lambda v: f"{v:,.4g}"))

q = "Precursor.Quantity" if "Precursor.Quantity" in d.columns else num[0]
print(f"\n== {q} quantiles by group")
print(
    d.groupby("grp")[q]
    .quantile([0.1, 0.25, 0.5, 0.75, 0.9])
    .unstack()
    .to_string(float_format=lambda v: f"{v:,.4g}")
)

# Deciles of DIA-NN's own intensity: the share of each decile that andes keeps says directly how
# far down the dynamic range andes reaches.
d["decile"] = pd.qcut(d[q].rank(method="first"), 10, labels=range(1, 11))
share = pd.crosstab(d["decile"], d["grp"], normalize="index")
share["n"] = pd.crosstab(d["decile"], d["grp"]).sum(axis=1)
print(f"\n== share of each {q} decile by group (decile 1 = dimmest)")
print(share.to_string(float_format=lambda v: f"{v:.3f}"))
