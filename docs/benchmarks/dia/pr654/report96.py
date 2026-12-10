"""report96.py EVAL_DIR OUT.md: one markdown table from the grade96 JSONs (one per dataset).

Per tool and dataset: mean target precursors and protein groups per run at the tool's own 1% q, the paired
entrapment FDP estimate (FDRBench, Wen et al., Nat Methods 2025) and the combined estimate at the precursor level
(highest run), protein-group combined FDP (highest run), ratio-accuracy median |error| for mixed-species designs,
wall time, peak RSS of the largest process (GNU time) and CPU efficiency on 96 threads. "Prec/run at paired FDP <= 1%"
is the target count at the largest q cut of the grid (0.001, 0.005, 0.01, 0.02, 0.05) whose paired entrapment FDP is
at most 1%, per run then averaged; a tool can only be read past q 0.01 where it writes those rows (DIA-NN to 0.05).
"""
import glob
import json
import os
import sys

ORDER = ["D1", "D2", "D3", "D4", "D5", "D6", "D7", "D8a", "CI-diapasef", "CI-exploris", "CI-astral",
         "PXD015912", "PXD002952", "PXD030304"]


def fmt(x, f):
    return "" if x is None else format(x, f)


def main(d, out):
    rows = ["| Dataset | Tool | Runs | Precursors/run | PG/run | Prec FDP paired (max) | Prec FDP comb (max) "
            "| PG FDP comb (max) | Prec/run at paired FDP <= 1% | Ratio |err| | Wall (min) | Peak RSS (GB) | CPU eff |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    rerun = False
    files = {os.path.basename(p)[:-5]: p for p in glob.glob(os.path.join(d, "*.json"))}
    for ds in [x for x in ORDER if x in files] + sorted(set(files) - set(ORDER)):
        for r in json.load(open(files[ds])):
            runs = r["runs"].values()
            n = len(runs)
            prec = sum(v["precursor"]["N_T"] for v in runs) / n
            pg = sum(v["protein_group"]["N_T"] for v in runs) / n
            pair = max(next(g for g in v["precursor_paired"] if abs(g["alpha"] - 0.01) < 1e-9)["paired"] or 0
                       for v in runs)
            comb = max(v["precursor"]["combined"] or 0 for v in runs)
            pgc = max(v["protein_group"]["combined"] or 0 for v in runs)
            cal = sum(max([g["N"] - g["N_E"] for g in v["precursor_paired"] if g["paired"] is not None
                           and g["paired"] <= 0.01] or [0]) for v in runs) / n
            q = r.get("quant", {}).get("median_abs_error")
            rerun |= bool(r["time"].get("finalize_rerun"))
            t = r["time"]
            rows.append(f"| {ds} | {r.get('label', r['tool'])} | {n} | {prec:,.0f} | {pg:,.0f} | {pair:.2%} | {comb:.2%} | {pgc:.2%} | {cal:,.0f} "
                        f"| {fmt(q, '.3f')} | {fmt(t.get('wall_s', 0) / 60, '.1f')}{' *' if t.get('finalize_rerun') else ''} "
                        f"| {fmt(t.get('peak_rss_gb'), '.1f')} | {fmt(t.get('cpu_eff'), '.0%')} |")
    if rerun:
        rows += ["", "`*` andes finalize ran in a separate follow-up job after a flag error; wall and CPU time are summed."]
    open(out, "w").write("\n".join(rows) + "\n")
    print("\n".join(rows))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
