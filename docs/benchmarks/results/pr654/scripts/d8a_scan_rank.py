"""Why did the dropped D8a precursors lose their own spectrum?

The focused search shows where each dropped precursor matches well: one scan, with a median of
nine matched fragments. This asks what happened at that same scan in the full-database run, which
reads the same file with the same slicing, so scan numbers mean the same thing in both.

For each dropped precursor it reports whether its peptide appears at that scan in the full run's
PIN at all, and how its focused matched-ion count compares with the counts that did survive to the
PIN. The PIN is written after the per-scan cut (`rerank_pin` keeps `--top-n` rows per spectrum), so
these rows are the survivors of the contest, not the 300-deep pool:

  present          the candidate survived the cut and the score or the rescoring dropped it later
  cut, fewer ions  absent, and every surviving row matched at least as many ions
  cut, more ions   absent although its count beats the weakest surviving row, so the cut dropped it
                   on score rather than on matched ions

Usage: d8a_scan_rank.py FOCUS.tsv FOCUS.psms FOCUS.pin FULL.pin [GROUP]
"""
import re
import sys

import numpy as np
import pandas as pd

focus_tsv, focus_psms, focus_pin, full_pin = sys.argv[1:5]
group = sys.argv[5] if len(sys.argv) > 5 else "dropped"

NFRAG = "NumMatchedMainIons"


def names_for(path, hdr, usecols):
    """Names for a PIN whose rows carry extra protein fields; the width is probed, not guessed."""
    for extra in (0, 2, 4, 8, 16, 32, 64):
        names = hdr + [f"extra{i}" for i in range(extra)]
        try:
            pd.read_csv(
                path,
                sep="\t",
                header=0,
                names=names,
                usecols=usecols,
                index_col=False,
                nrows=50_000,
                low_memory=False,
            )
            return names
        except (ValueError, pd.errors.ParserError):
            continue
    raise SystemExit(f"{path}: cannot find a column layout that parses")


def read_pin(path, usecols, keep=None):
    hdr = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    missing = [c for c in usecols if c not in hdr]
    if missing:
        raise SystemExit(f"{path}: missing columns {missing}")
    names = names_for(path, hdr, usecols)
    out = []
    for chunk in pd.read_csv(
        path,
        sep="\t",
        header=0,
        names=names,
        usecols=usecols,
        index_col=False,
        chunksize=1_000_000,
        low_memory=False,
    ):
        hit = chunk if keep is None else chunk[keep(chunk)]
        if not hit.empty:
            out.append(hit)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=usecols)


strip = lambda p: re.sub(r"[^A-Z]", "", re.sub(r"^[A-Z-]\.|\.[A-Z-]$", "", str(p)))

f = pd.read_csv(focus_tsv, sep="\t")
f = f[f["grp"] == group]
a = pd.read_csv(focus_psms, sep="\t", usecols=["PSMId", "charge", "q-value", "peptide"], index_col=False)
a["charge"] = pd.to_numeric(a["charge"], errors="coerce")
a = a.dropna(subset=["charge", "peptide"])
a["charge"] = a["charge"].astype(int)
a["key"] = list(zip(a["peptide"].map(strip), a["charge"]))
best = a.loc[a.groupby("key")["q-value"].idxmin()].set_index("key")
f["key"] = list(zip(f["seq"], f["z"]))
f["PSMId"] = f["key"].map(best["PSMId"])
f = f.dropna(subset=["PSMId"])
print(f"{group}: {len(f):,} precursors with a focused PSM")

want = set(f["PSMId"])
fp = read_pin(focus_pin, ["SpecId", "ScanNr", "Peptide", NFRAG], lambda c: c["SpecId"].isin(want))
fp["seq"] = fp["Peptide"].map(strip)
fp = fp.drop_duplicates(subset="SpecId").set_index("SpecId")
f = f.join(fp[["ScanNr", "seq", NFRAG]].rename(columns={"seq": "pin_seq"}), on="PSMId")
f = f.dropna(subset=["ScanNr"])
f["ScanNr"] = f["ScanNr"].astype(int)
print(f"{len(f):,} of them have a PIN row; scans of interest: {f['ScanNr'].nunique():,}")

scans = set(f["ScanNr"])
gp = read_pin(full_pin, ["ScanNr", "Peptide", NFRAG], lambda c: c["ScanNr"].isin(scans))
gp["seq"] = gp["Peptide"].map(strip)
print(f"full-run PIN rows at those scans: {len(gp):,}")

by_scan = gp.groupby("ScanNr")[NFRAG].agg(["size", "min", "max"])
present = set(zip(gp["ScanNr"], gp["seq"]))

f = f.join(by_scan, on="ScanNr")
f["kept_rows"] = f["size"].fillna(0)
f["in_full"] = [(s, q) in present for s, q in zip(f["ScanNr"], f["seq"])]
f["beats_weakest"] = f[NFRAG] > f["min"]
f["outcome"] = np.where(
    f["in_full"],
    "present",
    np.where(
        f["kept_rows"] == 0,
        "scan absent from the PIN",
        np.where(f["beats_weakest"], "cut, more ions", "cut, fewer ions"),
    ),
)
print("\n== what happened at the focused scan in the full run")
print(f["outcome"].value_counts().to_string())
print("\n== medians by outcome")
print(
    f.groupby("outcome")[[NFRAG, "min", "max", "kept_rows"]]
    .median()
    .rename(
        columns={NFRAG: "focused matched ions", "min": "weakest kept", "max": "best kept"}
    )
    .to_string(float_format=lambda v: f"{v:,.1f}")
)
