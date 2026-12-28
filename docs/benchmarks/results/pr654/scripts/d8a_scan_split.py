"""What beats a dropped D8a precursor at its own best scan: evidence, or RT agreement?

`d8a_scan_rank.py` showed that most dropped precursors are absent from the full run's PIN at the
scan where the focused search scores them well, and that for 5,582 of them the focused row matched
more ions than the weakest row that survived there. This asks the next question row by row: of the
rows the full run kept at that scan, how many carry less fragment evidence than the dropped
precursor and win anyway, and do they win on retention time?

The per-scan cut ranks by `z(RawScore) + z(spectral angle)` less the RT term (0.5 times the squared
RT z-score, capped at six sigma), so a row with less evidence can still outrank one with more when
its apex sits closer to its predicted RT. The arm that sets that weight to zero loses 24 % of the
identifications on D8a, so the term is right in general. This script asks whether it is right here.

The comparison reads RawScore from two searches of the same file against different databases, so it
first checks that the two are comparable on the group both tools keep: for a shared precursor found
at the same scan in both runs, the two RawScores must agree. The script prints that check and stops
when the median absolute difference is more than a tenth of the score's own spread.

Usage: d8a_scan_split.py FOCUS.tsv FOCUS.psms FOCUS.pin FULL.pin [GROUP]
"""

import re
import sys

import numpy as np
import pandas as pd

focus_tsv, focus_psms, focus_pin, full_pin = sys.argv[1:5]
group = sys.argv[5] if len(sys.argv) > 5 else "dropped"

NFRAG = "NumMatchedMainIons"
RAW = "RawScore"
ANGLE = "andesms2_spectral_angle"
RTD = "andesrt_rt_diff"
RTM = "andesrt_missing"
COLS = ["SpecId", "ScanNr", "Peptide", NFRAG, RAW, ANGLE, RTD, RTM]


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


def strip(p):
    return re.sub(r"[^A-Z]", "", re.sub(r"^[A-Z-]\.|\.[A-Z-]$", "", str(p)))


def rt_z(df):
    """|RT difference| in the PIN's units, with a missing prediction read as the capped distance."""
    d = pd.to_numeric(df[RTD], errors="coerce").abs()
    missing = pd.to_numeric(df[RTM], errors="coerce").fillna(1) != 0
    return d.mask(missing, np.inf)


def focused_rows(group_name):
    """One focused PIN row for each precursor of `group_name`, with its scan."""
    f = pd.read_csv(focus_tsv, sep="\t")
    f = f[f["grp"] == group_name]
    a = pd.read_csv(
        focus_psms,
        sep="\t",
        usecols=["PSMId", "charge", "q-value", "peptide"],
        index_col=False,
    )
    a["charge"] = pd.to_numeric(a["charge"], errors="coerce")
    a = a.dropna(subset=["charge", "peptide"])
    a["charge"] = a["charge"].astype(int)
    a["key"] = list(zip(a["peptide"].map(strip), a["charge"]))
    best = a.loc[a.groupby("key")["q-value"].idxmin()].set_index("key")
    f["key"] = list(zip(f["seq"], f["z"]))
    f["PSMId"] = f["key"].map(best["PSMId"])
    f = f.dropna(subset=["PSMId"])
    fp = read_pin(focus_pin, COLS, lambda c: c["SpecId"].isin(set(f["PSMId"])))
    fp["seq"] = fp["Peptide"].map(strip)
    fp = fp.drop_duplicates(subset="SpecId").set_index("SpecId")
    f = f.join(
        fp[["ScanNr", "seq", "Peptide", NFRAG, RAW, ANGLE, RTD, RTM]], on="PSMId", rsuffix="_pin"
    )
    f = f.dropna(subset=["ScanNr"])
    f["ScanNr"] = f["ScanNr"].astype(int)
    f["rt_abs"] = rt_z(f)
    return f


def main():
    f = focused_rows(group)
    print(f"{group}: {len(f):,} precursors with a focused PIN row at a scan")
    shared = focused_rows("shared")
    scans = set(f["ScanNr"]) | set(shared["ScanNr"])
    g = read_pin(full_pin, COLS, lambda c: c["ScanNr"].isin(scans))
    g["seq"] = g["Peptide"].map(strip)
    g["rt_abs"] = rt_z(g)
    print(f"full-run PIN rows at those scans: {len(g):,}")

    # Validity check: the same peptidoform at the same scan in both runs must score the same.
    j = shared.merge(
        g[["ScanNr", "Peptide", RAW]].rename(columns={RAW: "raw_full"}),
        on=["ScanNr", "Peptide"],
        how="inner",
    )
    if j.empty:
        raise SystemExit("no shared peptidoform appears at the same scan in both runs")
    d = (pd.to_numeric(j["raw_full"], errors="coerce") - pd.to_numeric(j[RAW], errors="coerce")).abs()
    spread = pd.to_numeric(g[RAW], errors="coerce").std()
    print(
        f"RawScore check on {len(j):,} shared rows: median |full - focused| = {d.median():.4f}, "
        f"q90 = {d.quantile(0.9):.4f}, against a full-run spread of {spread:.4f}"
    )
    print(
        f"  of those, exactly equal: {float((d < 1e-9).mean()):.1%}; "
        f"within a hundredth: {float((d < 0.01).mean()):.1%}"
    )
    if d.median() > 0.1 * spread:
        raise SystemExit(
            "the two searches do not score the same row the same way; the split below would compare"
            " two different scales"
        )

    # The split: for each dropped precursor, the kept rows at its scan that carry less evidence.
    gi = g.set_index("ScanNr")
    rows = []
    for scan, raw_f, ang_f, rt_f, n_f in zip(
        f["ScanNr"], f[RAW], f[ANGLE], f["rt_abs"], f[NFRAG]
    ):
        try:
            k = gi.loc[[scan]]
        except KeyError:
            continue
        raw_k = pd.to_numeric(k[RAW], errors="coerce")
        weaker = raw_k < float(raw_f)
        better_rt = k["rt_abs"] < float(rt_f)
        rows.append(
            {
                "kept": len(k),
                "weaker_evidence": int(weaker.sum()),
                "weaker_and_better_rt": int((weaker & better_rt).sum()),
                "best_kept_raw": float(raw_k.max()),
                "focused_raw": float(raw_f),
                "focused_rt": float(rt_f),
                "median_kept_rt": float(k["rt_abs"].replace(np.inf, np.nan).median()),
                "focused_ions": float(n_f),
            }
        )
    r = pd.DataFrame(rows)
    if r.empty:
        raise SystemExit("no scan of interest carries a kept row")
    print(f"\n== {len(r):,} dropped precursors whose scan has kept rows")
    print(f"kept rows per scan: median {r['kept'].median():,.0f}")
    print(
        "kept rows with less fragment evidence than the dropped row: "
        f"median {r['weaker_evidence'].median():,.0f} of {r['kept'].median():,.0f}"
    )
    print(
        "of those, kept rows that also sit closer to their predicted RT: "
        f"median {r['weaker_and_better_rt'].median():,.0f}"
    )
    at_least_one = (r["weaker_and_better_rt"] > 0).mean()
    print(
        f"dropped precursors with at least one such row: {at_least_one:.1%} "
        f"({int((r['weaker_and_better_rt'] > 0).sum()):,} of {len(r):,})"
    )
    print(
        f"\nRT distance (PIN units): dropped median {r['focused_rt'].replace(np.inf, np.nan).median():.4f}, "
        f"kept median {r['median_kept_rt'].median():.4f}, "
        f"dropped rows with no usable apex {float(np.isinf(r['focused_rt']).mean()):.1%}"
    )
    print(
        f"RawScore: dropped median {r['focused_raw'].median():.4f}, "
        f"best kept at the same scan {r['best_kept_raw'].median():.4f}"
    )


if __name__ == "__main__":
    main()
