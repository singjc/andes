"""Where do the DIA-NN precursors that andes misses get lost? One set, one andes arm.

usage: gap_funnel.py DIANN_REPORT ANDES_DIR OUT_TSV

Key: (stripped sequence, charge) per run. A DIA-NN precursor is one it reports at Q.Value <= 0.01
in that run. andes identified it when the study percolator target file holds it at q <= 0.01 in that
run. Every DIA-NN precursor andes misses falls in exactly one stage:

  pass1_absent   no target row of the pass-1 PIN (<run>.pin) carries it: never nominated
  study_absent   in the pass-1 PIN, but no target row of the study PIN (study.<run>.pin)
  scored_lost    in the study PIN, best study percolator q above 0.01 (or no percolator row)

For each stage it also prints DIA-NN's median log10 Precursor.Quantity, against the same for the
precursors both tools find, so a stage that holds only faint precursors shows as such.
"""
import math
import os
import re
import sys

import pandas as pd

diann, adir, out = sys.argv[1], sys.argv[2], sys.argv[3]
strip = lambda p: re.sub(r"[^A-Z]", "", re.sub(r"^[A-Z-]\.|\.[A-Z-]$", "", str(p)))

d = pd.read_parquet(diann, columns=["Run", "Stripped.Sequence", "Precursor.Charge", "Q.Value",
                                    "Precursor.Quantity"])
d = d[d["Q.Value"] <= 0.01]


def pin_keys(path):
    cols = pd.read_csv(path, sep="\t", nrows=0).columns
    zc = [c for c in cols if re.fullmatch(r"charge\d+", c, re.I)]
    keys = set()
    for ch in pd.read_csv(path, sep="\t", usecols=["Label", "Peptide"] + zc, index_col=False,
                          chunksize=500_000):
        ch = ch[ch["Label"] == 1]
        z = ch[zc].to_numpy().argmax(axis=1) + 1
        zs = [int(re.sub(r"\D", "", zc[k])) for k in range(len(zc))]
        keys.update(zip(ch["Peptide"].map(strip), [zs[i - 1] for i in z]))
    return keys


rows = []
for run in sorted(d["Run"].unique()):
    dr = d[d["Run"] == run]
    dq = {}
    for s, z, q in zip(dr["Stripped.Sequence"], dr["Precursor.Charge"], dr["Precursor.Quantity"]):
        k = (s, int(z))
        dq[k] = max(dq.get(k, 0.0), float(q) if q == q else 0.0)
    p1 = os.path.join(adir, f"{run}.pin")
    sp = os.path.join(adir, f"study.{run}.pin")
    pc = os.path.join(adir, f"study.{run}.percolator.target.psms.txt")
    if not (os.path.exists(p1) and os.path.exists(sp) and os.path.exists(pc)):
        print(f"{run}: missing andes files", file=sys.stderr)
        continue
    k1, ks = pin_keys(p1), pin_keys(sp)
    a = pd.read_csv(pc, sep="\t", usecols=["charge", "q-value", "peptide"], index_col=False)
    a["charge"] = pd.to_numeric(a["charge"], errors="coerce")
    a = a.dropna(subset=["charge"])
    best = {}
    for s, z, q in zip(a["peptide"].map(strip), a["charge"].astype(int), a["q-value"]):
        k = (s, z)
        best[k] = min(best.get(k, 1.0), float(q))
    found = {k for k, q in best.items() if q <= 0.01}
    stage = {}
    for k in dq:
        if k in found:
            stage[k] = "both"
        elif k not in k1:
            stage[k] = "pass1_absent"
        elif k not in ks:
            stage[k] = "study_absent"
        else:
            stage[k] = "scored_lost"
    lost_q = [best.get(k, 1.0) for k, s in stage.items() if s == "scored_lost"]
    for st in ["both", "pass1_absent", "study_absent", "scored_lost"]:
        ks_ = [k for k, s in stage.items() if s == st]
        qs = sorted(math.log10(dq[k]) for k in ks_ if dq[k] > 0)
        med = qs[len(qs) // 2] if qs else float("nan")
        rows.append((run, st, len(ks_), med))
    bins = [(0.02, "q<=0.02"), (0.05, "q<=0.05"), (0.2, "q<=0.2"), (1.01, "q>0.2")]
    prev = 0.01
    for hi, lab in bins:
        rows.append((run, "scored_lost " + lab, sum(prev < q <= hi for q in lost_q), float("nan")))
        prev = hi
    rows.append((run, "andes_only", len(found - set(dq)), float("nan")))

t = pd.DataFrame(rows, columns=["run", "stage", "n", "diann_median_log10_quantity"])
t.to_csv(out, sep="\t", index=False)
print(t.to_string(index=False))
