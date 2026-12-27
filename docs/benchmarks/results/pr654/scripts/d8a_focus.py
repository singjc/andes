"""Builds a focused search space from the D8a overlap: is the signal there, or is it the contest?

andes nominates candidates by a per-spectrum contest, so a precursor can fail either because its
fragments are not in any spectrum or because it loses that contest to 300 competitors. A focused
search space separates the two: with only these peptides in the database nothing competes, so a
precursor that stays unmatched has no evidence in the file at all.

Writes three files next to the output prefix:
  <prefix>.fasta    one entry per peptide, flanked so that trypsin returns the peptide itself
  <prefix>.tsv      peptide, charge, group and DIA-NN's RT and IM, for the analysis step
  <prefix>.counts   the group sizes

Groups: "dropped" (DIA-NN keeps it, andes scores it and does not), "shared" (both keep it, the
positive control) and "diann_only_never" (DIA-NN keeps it, andes never scores it).

Usage: d8a_focus.py DIANN_REPORT.parquet ANDES.percolator.target.psms.txt OUT_PREFIX [MAX_PER_GROUP]
"""
import re
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

diann, andes, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
cap = int(sys.argv[4]) if len(sys.argv) > 4 else 12_000

have = set(pq.ParquetFile(diann).schema.names)
cols = ["Stripped.Sequence", "Precursor.Charge", "Q.Value"]
cols += [c for c in ["RT", "IM", "Precursor.Quantity"] if c in have]
d = pd.read_parquet(diann, columns=cols)
d = d[d["Q.Value"] <= 0.01].copy()
d["key"] = list(zip(d["Stripped.Sequence"], d["Precursor.Charge"]))
d = d.loc[d.groupby("key")["Q.Value"].idxmin()]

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
d["grp"] = np.where(
    bq.isna(), "diann_only_never", np.where(bq <= 0.01, "shared", "dropped")
)
d = d.rename(columns={"Stripped.Sequence": "seq", "Precursor.Charge": "z"})

# Trypsin returns the peptide itself from "AAAR<peptide>AAA" when the peptide ends in K or R, so
# only those are kept; a peptide at a protein C-terminus does not and is dropped here.
d = d[d["seq"].str.endswith(("K", "R"))]
rng = np.random.default_rng(42)
take = []
for g, part in d.groupby("grp"):
    part = part.drop_duplicates(subset="seq")
    if len(part) > cap:
        part = part.iloc[rng.choice(len(part), cap, replace=False)]
    take.append(part)
sel = pd.concat(take, ignore_index=True)

with open(f"{prefix}.fasta", "w") as fh:
    for i, row in enumerate(sel.itertuples(), 1):
        fh.write(f">foc|F{i:06d}|{row.grp} focused {row.grp}\nAAAR{row.seq}AAA\n")
sel.to_csv(f"{prefix}.tsv", sep="\t", index=False)
with open(f"{prefix}.counts", "w") as fh:
    fh.write(sel["grp"].value_counts().to_string() + "\n")
print(sel["grp"].value_counts().to_string())
print(f"wrote {prefix}.fasta with {len(sel):,} entries")
