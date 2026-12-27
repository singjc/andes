"""Reads a focused D8a search: did the signal show up once nothing competed for the pool?

Takes the TSV written by `d8a_focus.py` and the PSM table and PIN of the focused andes run. For
each group it reports the share of peptides that got any PSM, the share identified at 1 % q, the
matched-fragment count of the best PSM and how far that PSM's retention time sits from DIA-NN's.

A dropped precursor that is found here has evidence in the file, and the full-database run lost it
to the per-spectrum contest. One that is still unmatched has no evidence andes can read.

Usage: d8a_focus_read.py FOCUS.tsv ANDES.percolator.target.psms.txt [ANDES.pin]
"""
import re
import sys

import numpy as np
import pandas as pd

focus, psms = sys.argv[1], sys.argv[2]
pin = sys.argv[3] if len(sys.argv) > 3 else None

f = pd.read_csv(focus, sep="\t")
a = pd.read_csv(
    psms, sep="\t", usecols=["PSMId", "charge", "q-value", "peptide"], index_col=False
)
a["charge"] = pd.to_numeric(a["charge"], errors="coerce")
a = a.dropna(subset=["charge", "peptide"])
a["charge"] = a["charge"].astype(int)
strip = lambda p: re.sub(r"[^A-Z]", "", re.sub(r"^[A-Z-]\.|\.[A-Z-]$", "", p))
a["seq"] = a["peptide"].map(strip)
a["key"] = list(zip(a["seq"], a["charge"]))
f["key"] = list(zip(f["seq"], f["z"]))
if not set(a["key"]) & set(f["key"]):
    raise SystemExit(f"{psms}: the keys do not match the focus list")

best = a.loc[a.groupby("key")["q-value"].idxmin()].set_index("key")
f["best_q"] = f["key"].map(best["q-value"])
f["PSMId"] = f["key"].map(best["PSMId"])

out = pd.DataFrame(
    {
        "peptides": f.groupby("grp").size(),
        "any PSM": f.groupby("grp")["best_q"].apply(lambda s: s.notna().mean()),
        "q <= 0.01": f.groupby("grp")["best_q"].apply(lambda s: (s <= 0.01).mean()),
        "median best q": f.groupby("grp")["best_q"].median(),
    }
)
print("== focused run by group")
print(out.to_string(float_format=lambda v: f"{v:.3f}"))

if pin:
    hdr = pd.read_csv(pin, sep="\t", nrows=0).columns.tolist()
    want = set(f["PSMId"].dropna())
    keep_cols = ["SpecId"] + [
        c
        for c in hdr
        if c.endswith(("dia_n_frag", "dia_apex_frac", "dia_sum_frac2", "dia_frag_log_int"))
    ]

    # A PIN row lists every protein of the peptide, so rows can carry more fields than the header.
    # The reader needs a name for each of those spare fields, and with `usecols` it also rejects
    # more names than the widest row holds, so the width is probed here instead of guessed.
    def names_for(path, hdr):
        for extra in (0, 2, 4, 8, 16, 32, 64):
            names = hdr + [f"extra{i}" for i in range(extra)]
            try:
                pd.read_csv(
                    path,
                    sep="\t",
                    header=0,
                    names=names,
                    usecols=keep_cols,
                    index_col=False,
                    nrows=50_000,
                    low_memory=False,
                )
                return names
            except (ValueError, pd.errors.ParserError):
                continue
        raise SystemExit(f"{path}: cannot find a column layout that parses")

    names = names_for(pin, hdr)
    rows = []
    for chunk in pd.read_csv(
        pin,
        sep="\t",
        header=0,
        names=names,
        usecols=keep_cols,
        index_col=False,
        chunksize=400_000,
        low_memory=False,
    ):
        hit = chunk[chunk["SpecId"].isin(want)]
        if not hit.empty:
            rows.append(hit)
    if rows:
        feats = pd.concat(rows, ignore_index=True).set_index("SpecId")
        j = f.join(feats, on="PSMId")
        cols = [c for c in feats.columns]
        print("\n== best-PSM features by group (medians)")
        print(j.groupby("grp")[cols].median().T.to_string(float_format=lambda v: f"{v:,.3f}"))
        nf = [c for c in cols if c.endswith("dia_n_frag")]
        if nf:
            print(f"\n== share of each group whose best PSM matches 6 or more fragments")
            print(
                j.groupby("grp")[nf[0]]
                .apply(lambda s: (s >= 6).mean())
                .to_string(float_format=lambda v: f"{v:.3f}")
            )
