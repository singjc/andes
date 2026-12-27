"""Do the D8a precursors andes never scores even fit the search space it was given?

Takes DIA-NN's report and one andes PSM table, keys both on (stripped sequence, charge), and for the
never-scored group reports the properties that the shared search space constrains: the number of
variable modifications DIA-NN assigned, the missed cleavages implied by the sequence, whether the
peptide ends in K or R (or is a protein C-terminus), and the length. Anything the search space
excludes cannot be nominated at any depth, so it has to be counted before anything else is blamed.

Usage: d8a_space.py DIANN_REPORT.parquet ANDES.percolator.target.psms.txt
"""
import re
import sys

import pandas as pd

diann, andes = sys.argv[1], sys.argv[2]
d = pd.read_parquet(
    diann,
    columns=["Stripped.Sequence", "Modified.Sequence", "Precursor.Charge", "Q.Value"],
)
d = d[d["Q.Value"] <= 0.01].copy()
d["key"] = list(zip(d["Stripped.Sequence"], d["Precursor.Charge"]))
d = d.drop_duplicates("key")

# `index_col=False` keeps the columns aligned on rows that name two proteins.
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

d["grp"] = [
    "shared" if k in ident else ("scored only" if k in scored else "never scored")
    for k in d["key"]
]

# A missed cleavage is a K or R that is not the last residue and is not followed by P.
seq = d["Stripped.Sequence"]
d["missed"] = [sum(1 for i, c in enumerate(s[:-1]) if c in "KR" and s[i + 1] != "P") for s in seq]
d["tryptic_end"] = [s.endswith(("K", "R")) for s in seq]
d["mods"] = d["Modified.Sequence"].str.count(r"\(UniMod")
d["len"] = seq.str.len()

print(d.groupby("grp").size().to_string(), "\n")
for col in ["missed", "mods", "tryptic_end"]:
    share = d.groupby("grp")[col].value_counts(normalize=True).unstack().round(4)
    print(f"== {col} by group\n{share.to_string()}\n")
print(
    "== length by group\n"
    + d.groupby("grp")["len"].describe(percentiles=[0.1, 0.5, 0.9])[
        ["count", "mean", "10%", "50%", "90%"]
    ].to_string()
)
