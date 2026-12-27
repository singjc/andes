"""Profile of DIA-NN's D8a precursors by whether andes scored them.

Groups DIA-NN's q <= 0.01 precursors into shared (andes q <= 0.01), scored-but-not-identified, and
never-scored, and compares their length, charge and DIA-NN precursor quantity, so that a nomination
hole can be told apart from a plain sensitivity limit.
"""
import re
import sys

import numpy as np
import pandas as pd

diann, andes = sys.argv[1], sys.argv[2]
cols = ["Stripped.Sequence", "Precursor.Charge", "Q.Value", "Precursor.Quantity", "Precursor.Normalised"]
d = pd.read_parquet(diann, columns=cols)
d = d[d["Q.Value"] <= 0.01].copy()
d["key"] = list(zip(d["Stripped.Sequence"], d["Precursor.Charge"]))
d = d.drop_duplicates("key")

# Proteins that share a peptide are written as extra tab-separated fields, so some rows carry one
# field more than the header. Without `index_col=False` pandas treats the first column as an index
# on those rows and every later column shifts, which puts protein ids in `peptide`.
a = pd.read_csv(
    andes, sep="\t", usecols=["charge", "q-value", "peptide"], index_col=False
)
# A large PSM file can make pandas infer `charge` as text in one chunk and as an integer in
# another, which silently keys every row against nothing. Force both sides to an integer.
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
if not scored:
    raise SystemExit(f"{andes}: no PSM rows parsed, so the overlap would be meaningless")
if not any(k in set(d["key"]) for k in list(scored)[:5000]):
    raise SystemExit(f"{andes}: no key matches DIA-NN at all, so the columns are misread")


def group(k):
    if k in ident:
        return "shared"
    return "scored only" if k in scored else "never scored"


d["grp"] = d["key"].map(group)
d["len"] = d["Stripped.Sequence"].str.len()
d["logq"] = np.log10(d["Precursor.Quantity"].clip(lower=1))
print(d.groupby("grp").agg(
    n=("key", "size"),
    median_len=("len", "median"),
    frac_short=("len", lambda s: (s <= 9).mean()),
    median_charge=("Precursor.Charge", "median"),
    frac_z2=("Precursor.Charge", lambda s: (s == 2).mean()),
    median_log10_quant=("logq", "median"),
    q10_log10_quant=("logq", lambda s: s.quantile(0.1)),
).to_string())
print()
print("DIA-NN quantity decile by group (share of each decile that andes never scored):")
d["dec"] = pd.qcut(d["Precursor.Quantity"].rank(method="first"), 10, labels=False)
print(d.groupby("dec")["grp"].value_counts(normalize=True).unstack().fillna(0).round(3).to_string())
