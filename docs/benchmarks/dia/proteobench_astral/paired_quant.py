"""Compare normalized quantities on matched sets, without refitting normalization.

Usage: paired_quant.py CONTROL_PARQUET ARM_PARQUET [ARM_PARQUET ...]
Uses ion_arms.quick and its PB_EXPECTED design. Each pair has its own shared
set. Precursor matching retains each arm's observed runs. Row matching retains
only positive, finite quantities observed in both arms. Normalization remains
the independent fit saved in each input, not a matched-set refit.
"""
import json
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from ion_arms import EXPECTED, quick, species

KEY = ["peptide", "charge"]
ROW = ["filename"] + KEY
QUANTITY = "quantity_normalized"


def eligible_keys(frame, runs):
    """The existing quick metric requires three observations and both conditions."""
    w = frame.pivot(index=KEY, columns="filename", values=QUANTITY).reindex(columns=runs)
    a = [r for r in runs if "_A_" in r]
    b = [r for r in runs if "_B_" in r]
    if not a or not b:
        raise ValueError("Expected condition markers _A_ and _B_ in run names")
    ok = (w.notna().sum(axis=1) >= 3) & w[a].notna().any(axis=1) & w[b].notna().any(axis=1)
    return w.index[ok]


def matched_frames(left, right, scope):
    """Return paired frames with identical eligible precursor keys."""
    runs = sorted(left.filename.unique())
    if runs != sorted(right.filename.unique()):
        raise ValueError("Run sets differ between arms")
    for frame in [left, right]:
        if frame.duplicated(ROW).any():
            raise ValueError("Duplicate run/peptide/charge keys")
    frames = []
    for frame in [left, right]:
        ok = np.isfinite(frame[QUANTITY]) & (frame[QUANTITY] > 0) & frame.species.notna()
        frames.append(frame[ok].copy())
    left, right = frames
    if scope == "rows":
        common = pd.MultiIndex.from_frame(left[ROW]).intersection(pd.MultiIndex.from_frame(right[ROW]))
        left = left[pd.MultiIndex.from_frame(left[ROW]).isin(common)]
        right = right[pd.MultiIndex.from_frame(right[ROW]).isin(common)]
    elif scope != "precursors":
        raise ValueError(f"Unknown matching scope {scope}")
    common = eligible_keys(left, runs).intersection(eligible_keys(right, runs))
    left = left[pd.MultiIndex.from_frame(left[KEY]).isin(common)]
    right = right[pd.MultiIndex.from_frame(right[KEY]).isin(common)]
    identities = left[KEY + ["species"]].drop_duplicates().merge(
        right[KEY + ["species"]].drop_duplicates(), on=KEY, validate="one_to_one")
    if not identities.species_x.equals(identities.species_y):
        raise ValueError("Species assignments differ between matched precursors")
    return left, right, runs


def summary(frame, runs):
    n, error, by, cv = quick(frame, QUANTITY, runs)
    return {"precursors": n, "rows": len(frame), "median_abs_log2_ratio_error": error,
            "median_condition_cv": cv,
            "species_error": {s: by[s] if np.isfinite(by[s]) else None for s in EXPECTED}}


def main():
    control, *arms = sys.argv[1:]
    cols = ROW + ["proteins", QUANTITY]
    base = pq.read_table(control, columns=cols).to_pandas()
    base["species"] = base.proteins.map(species)
    for arm in arms:
        other = pq.read_table(arm, columns=cols).to_pandas()
        other["species"] = other.proteins.map(species)
        for scope in ["precursors", "rows"]:
            a, b, runs = matched_frames(base, other, scope)
            sa, sb = summary(a, runs), summary(b, runs)
            if sa["precursors"] != sb["precursors"]:
                raise ValueError("Matched precursor counts differ")
            print(json.dumps({"control": control, "arm": arm, "matching": scope,
                              "normalization": "independently fitted in each input",
                              "control_metrics": sa, "arm_metrics": sb}, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
