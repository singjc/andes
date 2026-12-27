"""What are the DIA-NN D8a precursors that andes never scored?

Keys are (stripped sequence, charge). For the never-scored set this reports the charge and length
mix, how many of the sequences andes scored at some other charge, and how many are absent from the
FASTA digest andes was given (checked by substring against the protein sequences).
"""
import re
import sys
from collections import Counter

import pandas as pd

diann, andes, fasta = sys.argv[1], sys.argv[2], sys.argv[3]
d = pd.read_parquet(diann, columns=["Stripped.Sequence", "Precursor.Charge", "Q.Value"])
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
scored = set(zip(a["seq"], a["charge"]))
scored_seq = set(a["seq"])
best = a.groupby(list(zip(a["seq"], a["charge"])))["q-value"].min() if False else None

never = sorted(dk - scored)
print(f"never scored by andes: {len(never):,}")
print("charge:", dict(sorted(Counter(c for _, c in never).items())))
print("length:", dict(sorted(Counter(min(len(s) // 5 * 5, 35) for s, _ in never).items())))
print(f"sequence scored at another charge: {sum(1 for s, _ in never if s in scored_seq):,}")

prot = []
seq = []
for line in open(fasta):
    if line.startswith(">"):
        if seq:
            prot.append("".join(seq))
        seq = []
    else:
        seq.append(line.strip())
if seq:
    prot.append("".join(seq))
blob = "|".join(prot)
absent = [s for s, _ in never if s not in blob]
print(f"sequence not a substring of the FASTA: {len(absent):,}")
print("examples:", absent[:5])
# tryptic context of the ones that are present
import random
present = [s for s, _ in never if s in blob]
random.seed(0)
nterm_m = sum(1 for s in present if ("M" + s) in blob)
print(f"present, and 'M' + sequence is also in the FASTA (initial Met excision): {nterm_m:,}")
