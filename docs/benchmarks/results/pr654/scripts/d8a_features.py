"""Which features separate the D8a precursors andes keeps from the ones it scores and drops?

Takes DIA-NN's report, one andes PSM table and the matching PIN. For every DIA-NN precursor it
finds andes's best-scoring PSM, splits those PSMs into the ones andes keeps at 1 % q (shared) and
the ones it does not (scored only), then compares every PIN feature between the two groups and
prints the ones that separate them most. The point is to name the feature that fails on a true
precursor andes ranks near q = 1, rather than to guess.

Usage: d8a_features.py DIANN_REPORT.parquet ANDES.percolator.target.psms.txt ANDES.pin
"""
import re
import sys

import numpy as np
import pandas as pd

diann, andes, pin = sys.argv[1], sys.argv[2], sys.argv[3]
d = pd.read_parquet(diann, columns=["Stripped.Sequence", "Precursor.Charge", "Q.Value"])
d = d[d["Q.Value"] <= 0.01]
dk = set(zip(d["Stripped.Sequence"], d["Precursor.Charge"]))

# `index_col=False` keeps the columns aligned on rows that name two proteins, and the residues are
# kept without the `+57.02146` mass tags andes writes for modifications.
a = pd.read_csv(
    andes,
    sep="\t",
    usecols=["PSMId", "charge", "q-value", "peptide"],
    index_col=False,
)
a["charge"] = pd.to_numeric(a["charge"], errors="coerce")
a = a.dropna(subset=["charge", "peptide"])
a["charge"] = a["charge"].astype(int)
strip = lambda p: re.sub(r"[^A-Z]", "", re.sub(r"^[A-Z-]\.|\.[A-Z-]$", "", p))
a["key"] = list(zip(a["peptide"].map(strip), a["charge"]))
a = a[[k in dk for k in a["key"]]]
if a.empty:
    raise SystemExit(f"{andes}: the keys do not match DIA-NN, so the columns are misread")

best = a.loc[a.groupby("key")["q-value"].idxmin(), ["PSMId", "key", "q-value"]]
best["grp"] = np.where(best["q-value"] <= 0.01, "shared", "scored only")
want = dict(zip(best["PSMId"], best["grp"]))
print(best["grp"].value_counts().to_string(), "\n")

# A PIN row lists every protein of the peptide, so rows can carry more fields than the header. Name
# the header columns, add spare names for the overflow, and keep only the ones that are wanted.
hdr = pd.read_csv(pin, sep="\t", nrows=0).columns.tolist()
spare = [f"extra{i}" for i in range(64)]
skip = {"Label", "ScanNr", "FileName", "Peptide", "Proteins", "grp", *spare}
usecols = ["SpecId"] + [c for c in hdr if c not in skip and c != "SpecId"]
rows = []
for chunk in pd.read_csv(
    pin,
    sep="\t",
    header=0,
    names=hdr + spare,
    usecols=usecols,
    index_col=False,
    chunksize=400_000,
    low_memory=False,
):
    keep = chunk[chunk["SpecId"].isin(want)].copy()
    if not keep.empty:
        keep["grp"] = keep["SpecId"].map(want)
        rows.append(keep)
f = pd.concat(rows, ignore_index=True)
print(f"PIN rows matched: {len(f):,}\n")

feats = [c for c in f.columns if c not in {"SpecId", "grp"} and pd.api.types.is_numeric_dtype(f[c])]
g = f.groupby("grp")[feats].median()
if len(g) < 2:
    raise SystemExit("one group has no PIN rows")
spread = f[feats].quantile(0.75) - f[feats].quantile(0.25)
delta = (g.loc["shared"] - g.loc["scored only"]) / spread.replace(0, np.nan)
out = pd.DataFrame(
    {
        "shared_median": g.loc["shared"],
        "dropped_median": g.loc["scored only"],
        "gap_in_iqr": delta.round(3),
    }
).dropna()
out = out.reindex(out["gap_in_iqr"].abs().sort_values(ascending=False).index)
print("== features by how far the two groups sit apart, in interquartile ranges")
print(out.head(25).to_string())
