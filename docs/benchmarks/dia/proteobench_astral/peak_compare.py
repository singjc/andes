"""Paired peak-selection diagnostics for controlled experiment arms.

Usage: peak_compare.py DIANN_REPORT CONTROL_ROOT ARM_ROOT [ARM_ROOT ...]
Each root contains q/dia_pass2 and optionally fin_s42/STUDY.dia_quant.parquet.
Reference agreement is not identification truth. Counts from one seed are a
screening experiment, not a validated improvement. The saved nominee stamps
must agree before comparing apex choices. Keys for DIA-NN matching collapse
oxidation localization, as in the existing benchmark harness.
"""
import glob
import os
import sys

import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes

COLUMNS = ["spec_id", "decoy", "peptide", "charge", "p2_rtstar", "p2_llr", "p2_gap", "p2_angle", "p2_cor", "quant_rt_lo", "quant_rt_hi"]


def stamp(root, run):
    p = os.path.join(root, "q", "dia_pass2", "nominees", f"{run}.parquet")
    return (pq.ParquetFile(p).metadata.metadata or {}).get(b"andes.dia.stamp")


def reported(root):
    paths = glob.glob(os.path.join(root, "fin_s42", "*.dia_quant.parquet"))
    if len(paths) != 1:
        return None
    a = pq.read_table(paths[0], columns=["filename", "peptide", "charge"]).to_pandas()
    a["key"] = key_of_andes(a)
    return set(zip(a.filename, a.key))


def candidates(root, run, reference):
    path = os.path.join(root, "q", "dia_pass2", "xfer", f"{run}.parquet")
    c = pq.read_table(path, columns=COLUMNS).to_pandas()
    ndecoy = int(c.decoy.sum())
    ntarget = len(c) - ndecoy
    w = c.quant_rt_hi - c.quant_rt_lo
    cycle = float(w[w > 0].median()) / 4
    c = c[~c.decoy].copy()
    c["key"] = key_of_andes(c)
    c = c.sort_values("p2_llr", ascending=False).drop_duplicates("key").set_index("key")
    out = reference.join(c, how="left")
    out["distance"] = (out.p2_rtstar - out.RT).abs() / cycle
    out["same"] = out.distance <= 2
    out["cycle"] = cycle
    return out, ntarget, ndecoy


def main():
    rep, control, *arms = sys.argv[1:]
    d = pq.read_table(rep, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge", "RT"]).to_pandas()
    d = d[d["Q.Value"] <= 0.01].copy()
    d["key"] = d["Stripped.Sequence"] + "/" + d["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/" + d["Precursor.Charge"].astype(str)
    final = {root: reported(root) for root in [control] + arms}
    out = {root: [] for root in arms}
    paths = sorted(glob.glob(os.path.join(control, "q", "dia_pass2", "xfer", "*.parquet")))
    for path in paths:
        run = os.path.basename(path)[:-8]
        ref = d[d.Run == run].drop_duplicates("key").set_index("key")
        if ref.empty:
            continue
        base, nt, nd = candidates(control, run, ref)
        for root in arms:
            expected_stamp = stamp(control, run)
            if expected_stamp is None or expected_stamp != stamp(root, run):
                raise ValueError(f"Nominee stamp mismatch: {run}, {root}")
            arm, at, ad = candidates(root, run, ref)
            if (nt, nd) != (at, ad):
                raise ValueError(f"Candidate universe mismatch: {run}, {root}")
            j = pd.DataFrame(index=ref.index)
            j["run"] = run
            j["base_present"] = base.spec_id.notna()
            j["arm_present"] = arm.spec_id.notna()
            if not j.base_present.equals(j.arm_present):
                raise ValueError(f"Reference availability mismatch: {run}, {root}")
            j["base_same"] = base.same
            j["arm_same"] = arm.same
            j["baseline_tie"] = base.p2_gap == 0
            j["changed"] = (base.p2_rtstar - arm.p2_rtstar).abs() > 1e-4
            j["llr_lost"] = arm.p2_llr < base.p2_llr - 1e-5
            j["angle_delta"] = arm.p2_angle - base.p2_angle
            j["cor_delta"] = arm.p2_cor - base.p2_cor
            j["shift_cycles"] = (arm.p2_rtstar - base.p2_rtstar) / base.cycle
            if final[control] is not None and final[root] is not None:
                j["base_reported"] = [(run, k) in final[control] for k in j.index]
                j["arm_reported"] = [(run, k) in final[root] for k in j.index]
            out[root].append(j)
            print(f"{os.path.basename(root)} {run[-14:]}: reference same {base.same.sum()} -> {arm.same.sum()}, "
                  f"candidates target/decoy {nt}/{nd}, identical saved nominee stamp", flush=True)
    for root, parts in out.items():
        j = pd.concat(parts)
        print(f"\n== {os.path.basename(root)} versus {os.path.basename(control)}: {len(parts)} runs")
        print("reference RT agreement, all reference precursors (missing candidates count as false)")
        print(pd.crosstab(j.base_same, j.arm_same).to_string())
        p = j[j.base_present]
        print(f"n={len(p)}, changed apex={p.changed.mean():.4f}, baseline distant tie={p.baseline_tie.mean():.4f}")
        for tie, g in p.groupby("baseline_tie"):
            print(f"  baseline tie={tie}: n={len(g)}, changed={g.changed.mean():.4f}, "
                  f"same {g.base_same.mean():.4f}->{g.arm_same.mean():.4f}, "
                  f"lower presence LLR={g.llr_lost.mean():.4f}, median cycle shift={g.shift_cycles.median():+.2f}, "
                  f"median angle delta={g.angle_delta.median():+.4f}, cor delta={g.cor_delta.median():+.4f}")
        if "base_reported" in j:
            print("reported reference precursors, seed42")
            print(pd.crosstab(j.base_reported, j.arm_reported).to_string())
            for outcome, g in j.groupby("base_reported"):
                print(f"  baseline reported={outcome}: same {g.base_same.mean():.4f}->{g.arm_same.mean():.4f}, n={len(g)}")


if __name__ == "__main__":
    main()
