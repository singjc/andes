"""How many of DIA-NN's D8a precursors does andes score at all, and where do they rank?

Reads DIA-NN's report.parquet (precursor q <= 0.01 targets) and andes's run percolator target PSMs
(every row, any q), keys both on (stripped sequence, charge), and reports the overlap and the q
distribution of andes's rows for DIA-NN-only keys.
"""
import re
import sys

import pandas as pd

diann, andes = sys.argv[1], sys.argv[2]
d = pd.read_parquet(diann, columns=["Stripped.Sequence", "Precursor.Charge", "Q.Value", "Modified.Sequence"])
d = d[d["Q.Value"] <= 0.01]
dk = set(zip(d["Stripped.Sequence"], d["Precursor.Charge"]))

# Some rows carry an extra protein field, so `index_col=False` is what stops pandas shifting every
# later column on those rows and putting protein ids in `peptide`.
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
a["seq"] = a["peptide"].map(strip)
a["key"] = list(zip(a["seq"], a["charge"]))
best = a.groupby("key")["q-value"].min()
ak01 = set(best[best <= 0.01].index)
scored = set(best.index)

print(f"DIA-NN precursors q<=0.01      : {len(dk):,}")
print(f"andes precursors q<=0.01       : {len(ak01):,}")
print(f"andes precursors scored at all : {len(scored):,}")
print(f"shared at q<=0.01              : {len(dk & ak01):,}")
missing = dk - ak01
print(f"DIA-NN only                    : {len(missing):,}")
print(f"  of those, andes scored        : {len(missing & scored):,}")
print(f"  of those, never scored        : {len(missing - scored):,}")
q = best[list(missing & scored)]
for cut in [0.02, 0.05, 0.1, 0.25, 0.5, 1.0]:
    print(f"  andes q <= {cut:<5}              : {(q <= cut).sum():,}")
print(f"andes only at q<=0.01          : {len(ak01 - dk):,}")
