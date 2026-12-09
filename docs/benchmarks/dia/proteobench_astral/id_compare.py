"""Identification counts of DIA pass-2 arms against a control, with DIA-NN overlap.

Usage: id_compare.py DIANN_REPORT CONTROL_PARQUET ARM_PARQUET [ARM_PARQUET ...]

Each parquet is a finalized `<study>.dia_quant.parquet` (rows at reported q <= 0.01, own
and transferred, missing quantities included). For each run the script counts reported
precursors (stripped sequence / oxidations / charge, as error_budget.key_of_andes), split
into own and transfer evidence, and how many of them DIA-NN reports at Q.Value <= 0.01 in
that run. It then counts, per arm against the control, the precursors gained and lost and
the share of each that DIA-NN reports. Agreement with DIA-NN is not identity truth: on
these studies no entrapment exists, so the false-discovery check is the separate
entrapment run.
"""
import json
import os
import sys

import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes  # noqa: E402


def load(path):
    """Reported rows of one finalized table, one per run and precursor key (oxidation-site
    isomers share a key; their count is returned)."""
    a = pq.read_table(path, columns=["filename", "peptide", "charge", "evidence_type"]).to_pandas()
    a["key"] = key_of_andes(a)
    a = a.sort_values(["filename", "key", "evidence_type"])
    dup = a.duplicated(["filename", "key"])
    return a[~dup], int(dup.sum())


def diann_keys(path):
    d = pq.read_table(path, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence",
                                     "Precursor.Charge"]).to_pandas()
    d = d[d["Q.Value"] <= 0.01]
    key = (d["Stripped.Sequence"] + "/" + d["Modified.Sequence"].str.count("UniMod:35").astype(str)
           + "/" + d["Precursor.Charge"].astype(str))
    return {run: set(k) for run, k in key.groupby(d.Run)}


def per_run(a, dn):
    out = {}
    for run, g in a.groupby("filename"):
        ref = dn.get(run, set())
        own = g[g.evidence_type == "identified"]
        out[run] = {"reported": len(g), "own": len(own), "transfer": len(g) - len(own),
                    "in_diann": int(g.key.isin(ref).sum()), "diann": len(ref)}
    return out


def main():
    dn = diann_keys(sys.argv[1])
    ctl, cdup = load(sys.argv[2])
    res = {"control": {"path": sys.argv[2], "isomer_rows_merged": cdup, "runs": per_run(ctl, dn)}, "arms": []}
    cset = set(zip(ctl.filename, ctl.key))
    for path in sys.argv[3:]:
        a, adup = load(path)
        aset = set(zip(a.filename, a.key))
        gained, lost = aset - cset, cset - aset
        res["arms"].append({
            "path": path, "isomer_rows_merged": adup, "runs": per_run(a, dn),
            "gained": len(gained), "lost": len(lost),
            "gained_in_diann": sum(k in dn.get(r, set()) for r, k in gained),
            "lost_in_diann": sum(k in dn.get(r, set()) for r, k in lost),
        })
    for side in [res["control"]] + res["arms"]:
        side["total"] = {k: sum(r[k] for r in side["runs"].values())
                         for k in ["reported", "own", "transfer", "in_diann", "diann"]}
    print(json.dumps(res))


if __name__ == "__main__":
    main()
