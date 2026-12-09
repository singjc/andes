"""Does a pass-2 arm put DIA-NN's 1 % precursors on DIA-NN's peak more often than the control?

Usage: apex_agree.py DIANN_REPORT CONTROL_QDIR ARM_QDIR [ARM_QDIR ...]

Reads each run's own pass-2 table (`<qdir>/dia_pass2/<run>.parquet`, before transfer), keeps
target rows whose precursor DIA-NN reports at Q.Value <= 0.01 in that run (best p2_llr row per
precursor key), and counts rows whose `p2_rtstar` lies within TOL_MIN of DIA-NN's RT. The
comparison is over the precursors present in every table. Agreement with DIA-NN is not
identity truth.
"""
import glob
import json
import os
import sys

import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes  # noqa: E402

TOL_MIN = 0.03


def main():
    rep, *qdirs = sys.argv[1:]
    d = pq.read_table(rep, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence",
                                    "Precursor.Charge", "RT"]).to_pandas()
    d = d[d["Q.Value"] <= 0.01].copy()
    d["key"] = (d["Stripped.Sequence"] + "/" + d["Modified.Sequence"].str.count("UniMod:35").astype(str)
                + "/" + d["Precursor.Charge"].astype(str))
    out = {"tol_min": TOL_MIN, "arms": qdirs, "runs": {}}
    tot = None
    for path in sorted(glob.glob(os.path.join(qdirs[0], "dia_pass2", "*.parquet"))):
        run = os.path.basename(path)[:-len(".parquet")]
        ref = d[d.Run == run].drop_duplicates("key").set_index("key").RT
        rts = []
        for q in qdirs:
            t = pq.read_table(os.path.join(q, "dia_pass2", f"{run}.parquet"),
                              columns=["decoy", "peptide", "charge", "p2_llr", "p2_rtstar"]).to_pandas()
            t = t[~t.decoy].copy()
            t["key"] = key_of_andes(t)
            t = t.sort_values("p2_llr", ascending=False).drop_duplicates("key").set_index("key")
            rts.append(t.p2_rtstar[t.index.isin(ref.index)])
        common = rts[0].index
        for r in rts[1:]:
            common = common.intersection(r.index)
        agree = [int(((r.loc[common] - ref.loc[common]).abs() <= TOL_MIN).sum()) for r in rts]
        out["runs"][run] = {"diann": len(ref), "common": len(common), "agree": agree}
        tot = [a + b for a, b in zip(tot, agree)] if tot else agree
    out["total_agree"] = tot
    out["total_common"] = sum(r["common"] for r in out["runs"].values())
    print(json.dumps(out))


if __name__ == "__main__":
    main()
