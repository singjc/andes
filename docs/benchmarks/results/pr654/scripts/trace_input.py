"""Build an ANDES_DIA_TRACE file for one run: DIA-NN precursors andes never nominated, plus a
control sample of precursors both tools find, with DIA-NN's own elution bounds.

usage: trace_input.py DIANN_REPORT ANDES_DIR RUN OUT_TSV

Lines: stripped sequence, charge, neutral mass (Precursor.Mz x charge less the charge's protons),
RT.Start and RT.Stop in seconds, and a label (absent or both) as a sixth column the reader ignores.
The control sample is every k-th shared precursor, k chosen so it is about as large as the absent
set, so the gate and selection rates of the two can be compared directly.
"""
import re
import sys

import pandas as pd

PROTON = 1.007276466812
diann, adir, run, out = sys.argv[1:5]
strip = lambda p: re.sub(r"[^A-Z]", "", re.sub(r"^[A-Z-]\.|\.[A-Z-]$", "", str(p)))

d = pd.read_parquet(diann, columns=["Run", "Stripped.Sequence", "Precursor.Charge", "Precursor.Mz",
                                    "RT.Start", "RT.Stop", "Q.Value"])
d = d[(d["Run"] == run) & (d["Q.Value"] <= 0.01)].drop_duplicates(["Stripped.Sequence", "Precursor.Charge"])

cols = pd.read_csv(f"{adir}/{run}.pin", sep="\t", nrows=0).columns
zc = [c for c in cols if re.fullmatch(r"charge\d+", c, re.I)]
zs = [int(re.sub(r"\D", "", c)) for c in zc]
k1 = set()
for ch in pd.read_csv(f"{adir}/{run}.pin", sep="\t", usecols=["Label", "Peptide"] + zc,
                      index_col=False, chunksize=500_000):
    ch = ch[ch["Label"] == 1]
    z = ch[zc].to_numpy().argmax(axis=1)
    k1.update(zip(ch["Peptide"].map(strip), [zs[i] for i in z]))
a = pd.read_csv(f"{adir}/study.{run}.percolator.target.psms.txt", sep="\t",
                usecols=["charge", "q-value", "peptide"], index_col=False)
a["charge"] = pd.to_numeric(a["charge"], errors="coerce")
a = a.dropna(subset=["charge"])
a = a[a["q-value"] <= 0.01]
found = set(zip(a["peptide"].map(strip), a["charge"].astype(int)))

keys = list(zip(d["Stripped.Sequence"], d["Precursor.Charge"].astype(int)))
lab = ["absent" if (k not in k1 and k not in found) else ("both" if k in found else "other")
       for k in keys]
d = d.assign(lab=lab)
absent = d[d["lab"] == "absent"]
both = d[d["lab"] == "both"]
step = max(1, len(both) // max(1, len(absent)))
both = both.iloc[::step]
t = pd.concat([absent, both])
z = t["Precursor.Charge"].astype(int)
pd.DataFrame({
    "seq": t["Stripped.Sequence"], "z": z, "mass": t["Precursor.Mz"] * z - z * PROTON,
    "rt0": t["RT.Start"] * 60.0, "rt1": t["RT.Stop"] * 60.0, "lab": t["lab"],
}).to_csv(out, sep="\t", header=False, index=False, float_format="%.5f")
print(f"{run}: {len(absent)} absent, {len(both)} both (every {step}th) -> {out}")
