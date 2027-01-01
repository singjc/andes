"""Who are the DIA-NN precursors andes never nominates? Search-space checks on one andes arm.

usage: gap_space.py DIANN_REPORT ANDES_DIR FASTA

For each run, the DIA-NN precursors at Q.Value <= 0.01 that no target row of the pass-1 PIN carries
(`pass1_absent`) are compared with the ones andes identifies at q <= 0.01 (`both`): charge, length,
internal missed cleavages (K or R not before P), protein N-terminal start after an initial Met, and
whether andes scored the same sequence at another charge.
"""
import os
import re
import sys
from collections import Counter

import pandas as pd

diann, adir, fasta = sys.argv[1], sys.argv[2], sys.argv[3]
strip = lambda p: re.sub(r"[^A-Z]", "", re.sub(r"^[A-Z-]\.|\.[A-Z-]$", "", str(p)))

prots = []
cur = []
for line in open(fasta):
    if line.startswith(">"):
        if cur:
            prots.append("".join(cur))
        cur = []
    else:
        cur.append(line.strip())
if cur:
    prots.append("".join(cur))
starts = {p[1:40] for p in prots if p.startswith("M")}
prefixes = {s[:k] for s in starts for k in range(1, len(s) + 1)}

d = pd.read_parquet(diann, columns=["Run", "Stripped.Sequence", "Precursor.Charge", "Q.Value"])
d = d[d["Q.Value"] <= 0.01]


def pin_keys(path):
    cols = pd.read_csv(path, sep="\t", nrows=0).columns
    zc = [c for c in cols if re.fullmatch(r"charge\d+", c, re.I)]
    zs = [int(re.sub(r"\D", "", c)) for c in zc]
    keys = set()
    for ch in pd.read_csv(path, sep="\t", usecols=["Label", "Peptide"] + zc, index_col=False,
                          chunksize=500_000):
        ch = ch[ch["Label"] == 1]
        z = ch[zc].to_numpy().argmax(axis=1)
        keys.update(zip(ch["Peptide"].map(strip), [zs[i] for i in z]))
    return keys


def mc(s):
    return sum(1 for i, c in enumerate(s[:-1]) if c in "KR" and s[i + 1] != "P")


def describe(keys, seqs1):
    n = len(keys)
    if n == 0:
        return {}
    c = Counter(z for _, z in keys)
    L = sorted(len(s) for s, _ in keys)
    return {
        "n": n,
        "z1": c[1] / n, "z2": c[2] / n, "z3": c[3] / n, "z4+": sum(v for z, v in c.items() if z >= 4) / n,
        "len_med": L[n // 2], "len<7": sum(l < 7 for l in L) / n, "len>30": sum(l > 30 for l in L) / n,
        "mc0": sum(mc(s) == 0 for s, _ in keys) / n, "mc1": sum(mc(s) == 1 for s, _ in keys) / n,
        "mc2+": sum(mc(s) >= 2 for s, _ in keys) / n,
        "seq_other_z": sum(s in seqs1 for s, _ in keys) / n,
    }


for run in sorted(d["Run"].unique()):
    p1 = os.path.join(adir, f"{run}.pin")
    pc = os.path.join(adir, f"study.{run}.percolator.target.psms.txt")
    if not (os.path.exists(p1) and os.path.exists(pc)):
        continue
    dr = d[d["Run"] == run]
    dk = set(zip(dr["Stripped.Sequence"], dr["Precursor.Charge"].astype(int)))
    k1 = pin_keys(p1)
    seqs1 = {s for s, _ in k1}
    a = pd.read_csv(pc, sep="\t", usecols=["charge", "q-value", "peptide"], index_col=False)
    a["charge"] = pd.to_numeric(a["charge"], errors="coerce")
    a = a.dropna(subset=["charge"])
    a = a[a["q-value"] <= 0.01]
    found = set(zip(a["peptide"].map(strip), a["charge"].astype(int)))
    absent = {k for k in dk if k not in k1 and k not in found}
    both = dk & found
    nterm = lambda ks: sum(s in prefixes for s, _ in ks) / max(len(ks), 1)
    print(f"== {run}")
    for name, ks in (("both", both), ("pass1_absent", absent)):
        r = describe(ks, seqs1)
        r["protein_nterm_after_met"] = nterm(ks)
        print(name, " ".join(f"{k}={v:.3f}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()))
    lb = Counter(len(s) for s, _ in both)
    la = Counter(len(s) for s, _ in absent)
    print("length: never-nominated share of DIA-NN precursors andes lacks or finds")
    print(" ".join(f"{L}:{la[L] / max(la[L] + lb[L], 1):.2f}({la[L] + lb[L]})" for L in range(7, 31)))
