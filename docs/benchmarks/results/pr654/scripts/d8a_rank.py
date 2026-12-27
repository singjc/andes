"""How badly does andes rank the D8a precursors it scores but does not identify?

Keyed on (stripped sequence, charge) as the other D8a diagnostics are, this takes the DIA-NN
precursors that andes scores somewhere in its PSM table but does not keep at 1 % q, and reports the
distribution of andes's best q for them, next to the same distribution for the precursors both tools
keep. A group sitting just above the cut is a calibration or rescoring question; a group sitting near
q = 1 means the score itself does not see them.

Usage: d8a_rank.py DIANN_REPORT.parquet ANDES.percolator.target.psms.txt
"""
import re
import sys

import numpy as np
import pandas as pd

diann, andes = sys.argv[1], sys.argv[2]
d = pd.read_parquet(
    diann, columns=["Stripped.Sequence", "Precursor.Charge", "Q.Value", "Precursor.Quantity"]
)
d = d[d["Q.Value"] <= 0.01].copy()
d["key"] = list(zip(d["Stripped.Sequence"], d["Precursor.Charge"]))
d = d.drop_duplicates("key")

# `index_col=False` keeps the columns aligned on rows that name two proteins, and the residues are
# kept without the `+57.02146` mass tags andes writes for modifications.
a = pd.read_csv(
    andes, sep="\t", usecols=["charge", "q-value", "peptide"], index_col=False
)
a["charge"] = pd.to_numeric(a["charge"], errors="coerce")
a = a.dropna(subset=["charge", "peptide"])
a["charge"] = a["charge"].astype(int)
strip = lambda p: re.sub(r"[^A-Z]", "", re.sub(r"^[A-Z-]\.|\.[A-Z-]$", "", p))
a["key"] = list(zip(a["peptide"].map(strip), a["charge"]))
best = a.groupby("key")["q-value"].min()
if not len(best) or not any(k in set(d["key"]) for k in list(best.index)[:5000]):
    raise SystemExit(f"{andes}: the keys do not match DIA-NN, so the columns are misread")

d["best_q"] = d["key"].map(best)
d["grp"] = np.where(
    d["best_q"].isna(),
    "never scored",
    np.where(d["best_q"] <= 0.01, "shared", "scored only"),
)
print(d.groupby("grp").size().to_string(), "\n")

miss = d[d["grp"] == "scored only"]
bins = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 0.8, 1.01]
cut = pd.cut(miss["best_q"], bins, right=False)
tab = cut.value_counts().sort_index().to_frame("precursors")
tab["share"] = (tab["precursors"] / len(miss)).round(4)
tab["cumulative"] = tab["share"].cumsum().round(4)
print("== andes best q of the DIA-NN precursors it scores but does not keep")
print(tab.to_string(), "\n")
print("median best q", round(float(miss["best_q"].median()), 4))
print(
    "DIA-NN quantity, log10 median: scored only",
    round(float(np.log10(miss["Precursor.Quantity"].clip(lower=1)).median()), 3),
    "| shared",
    round(
        float(
            np.log10(d.loc[d["grp"] == "shared", "Precursor.Quantity"].clip(lower=1)).median()
        ),
        3,
    ),
)
