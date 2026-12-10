#!/usr/bin/env python3
"""PLAN_PRIDE_BENCH evaluator: OpenDIA (precursors.tsv, protein_groups.tsv) and DIA-NN 2.2 (report.parquet) graded the
same way against the FDRBench protein-level entrapment FASTA that both tools searched. Entrapment labels are read here
only. Per run, at the tool's own run-level q <= 0.01 (DIA-NN Q.Value, OpenDIA run_q_value):

  precursors     target precursors (unmodified peptide I->L, charge, number of modifications); entrapment = every
                 protein ends with _p_target. FDP lower = N_E/N, combined = N_E(1+1/r)/N with r = 1 (FDRBench protein
                 level, one shuffled entrapment protein per target protein), paired = FDRBench eq. 4 with the
                 composition-checked pair map (paired.py). The paired estimator needs a score: OpenDIA
                 discriminant_score, DIA-NN rank by (Q.Value, PEP).
  peptides       distinct unmodified sequences (I->L) of accepted precursors; lower and combined FDP.
  proteins       distinct accessions with an accepted precursor that maps to that one protein only; lower/combined.
  protein groups OpenDIA protein_groups.tsv rows with run_q_value <= 0.01 (run-specific context, targets); DIA-NN
                 distinct Protein.Group with Q.Value <= 0.01 and PG.Q.Value <= 0.01 (its usual count). A group is an
                 entrapment when every member ends with _p_target; lower/combined.
  species        accepted non-entrapment precursors by organism (FASTA OS=), for the mixed-species and single-species
                 runs (a foreign-species ID in a single-species run is a second, independent false-ID signal).
Also: wall time, peak RSS and CPU time from GNU time (the whole job, all runs).

Usage: eval_bench.py OUT.json ARM_DIR FASTA DESIGN [ARM_DIR FASTA DESIGN ...]   (ARM_DIR = runs/<arm>, with <arm>.time
next to it; DESIGN a key of DESIGNS for the ratio accuracy of a mixed-species set, or - for none)
PR 654 extension: also grades andes `quant finalize` output (a directory with one *.dia_quant.parquet and its
*.pg.parquet) and reports precursor-level ratio accuracy (`quant`) for designs with >= 2 runs per condition.
"""
import gzip, json, math, os, re, sys
from collections import defaultdict

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paired  # noqa: E402

ALPHA = 0.01
GRID = [0.001, 0.005, 0.01, 0.02, 0.05]
R = 1.0
LABEL = paired.LABEL
SPLIT = re.compile(r"[;,]")


def is_e(prots):
    ps = [p for p in SPLIT.split(prots) if p]
    return bool(ps) and all(p.endswith(LABEL) for p in ps)


def organisms(fasta):
    org = {}
    for head, _ in paired.read_fasta(fasta):
        acc = head.split("|")[1] if "|" in head else head.split()[0]
        m = re.search(r" OS=(.+?) OX=", head)
        sp = m.group(1).split()[:2] if m else ["?"]
        org[acc] = " ".join(sp)
    return org


def gnu_time(path):
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        line = line.strip()
        if line.startswith("Elapsed (wall clock) time"):
            v = line.rsplit(" ", 1)[1].split(":")
            out["wall_s"] = sum(float(x) * 60 ** i for i, x in enumerate(reversed(v)))
        elif line.startswith("Maximum resident set size"):
            out["peak_rss_gb"] = int(line.rsplit(" ", 1)[1]) / 1024 ** 2
        elif line.startswith("User time"):
            out["user_s"] = float(line.rsplit(" ", 1)[1])
        elif line.startswith("System time"):
            out["sys_s"] = float(line.rsplit(" ", 1)[1])
        elif line.startswith("Exit status"):
            out["exit"] = int(line.rsplit(" ", 1)[1])
    return out


def arm_time(arm_dir, threads=96):
    """GNU time of the whole job, plus an andes finalize-only follow-up (`<arm>.finalize.time`) when the first
    finalize failed: wall and CPU seconds add, peak RSS is the larger. cpu_eff = (user + sys) / (wall x threads)."""
    base = arm_dir.rstrip("/")
    t = gnu_time(base + ".time")
    f = gnu_time(base + ".finalize.time")
    if f:
        for k in ("wall_s", "user_s", "sys_s"):
            t[k] = t.get(k, 0.0) + f.get(k, 0.0)
        t["peak_rss_gb"] = max(t.get("peak_rss_gb", 0.0), f.get("peak_rss_gb", 0.0))
        t["exit"] = f.get("exit")
        t["finalize_rerun"] = True
    if t.get("wall_s"):
        t["cpu_eff"] = (t.get("user_s", 0.0) + t.get("sys_s", 0.0)) / (t["wall_s"] * threads)
    return t


def nmods(seq):
    return seq.count("(")


def load_opendia(d):
    p = os.path.join(d, "precursors.tsv")
    f = gzip.open(p + ".gz", "rt") if not os.path.exists(p) else open(p)
    t = pd.read_csv(f, sep="\t", usecols=["run", "sequence", "unmodified_sequence", "charge", "proteins",
                                           "discriminant_score", "run_q_value", "global_q_value", "decoy"],
                    dtype={"decoy": str, "proteins": str})
    t = t[t.decoy == "false"].copy()
    t = t[t.discriminant_score.apply(lambda s: math.isfinite(s) and s > -1e29)]
    pre = pd.DataFrame({"run": t.run, "pep": t.unmodified_sequence.str.replace("I", "L"), "z": t.charge.astype(int),
                        "k": t.sequence.map(nmods), "score": t.discriminant_score, "q": t.run_q_value,
                        "gq": t.global_q_value, "prots": t.proteins.fillna(""), "ms": t.sequence})
    g = pd.read_csv(os.path.join(d, "protein_groups.tsv"), sep="\t", dtype={"decoy": str, "proteins": str})
    g = g[(g.decoy == "false") & (g.inference_context == "run-specific") & (g.run_q_value <= ALPHA)]
    groups = {r: list(x.proteins.fillna("")) for r, x in g.groupby("run")}
    return pre, groups


def load_diann(d):
    cols = ["Run", "Modified.Sequence", "Stripped.Sequence", "Precursor.Charge", "Protein.Ids", "Protein.Group",
            "Q.Value", "PEP", "PG.Q.Value", "Global.Q.Value"]
    t = pd.read_parquet(os.path.join(d, "report.parquet"), columns=cols)
    t = t.sort_values(["Run", "Q.Value", "PEP"]).reset_index(drop=True)
    t["rank"] = t.groupby("Run").cumcount()
    pre = pd.DataFrame({"run": t.Run, "pep": t["Stripped.Sequence"].str.replace("I", "L"),
                        "z": t["Precursor.Charge"].astype(int), "k": t["Modified.Sequence"].map(nmods),
                        "score": -t["rank"].astype(float), "q": t["Q.Value"], "gq": t["Global.Q.Value"],
                        "prots": t["Protein.Ids"].fillna(""), "ms": t["Modified.Sequence"]})
    a = t[(t["Q.Value"] <= ALPHA) & (t["PG.Q.Value"] <= ALPHA)]
    groups = {r: sorted(set(x["Protein.Group"])) for r, x in a.groupby("Run")}
    return pre, groups


def load_andes(d):
    """andes `quant finalize` output: `<stem>.dia_quant.parquet` (one row per run and precursor, identified or
    transferred, `q_value` the run-level precursor q) and `<stem>.pg.parquet` (protein groups; `pg_qvalue` on a
    single-run study, null on a multi-run study where `global_qvalue` is the protein-group q and `grouped_runs` the
    runs the group is reported in). andes
    writes no score column: the paired estimator ranks by q, as for DIA-NN. Protein tokens `sp|ACC|NAME` become ACC."""
    import glob
    q = glob.glob(os.path.join(d, "*.dia_quant.parquet"))
    if len(q) != 1:
        raise SystemExit(f"{d}: expected one *.dia_quant.parquet, found {len(q)}")
    t = pd.read_parquet(q[0], columns=["filename", "peptide", "charge", "proteins", "q_value"])
    core = t.peptide.str.replace(r"^[A-Z-]\.|\.[A-Z-]$", "", regex=True)
    accs = t.proteins.fillna("").map(
        lambda p: ";".join(x.split("|")[1] if x.count("|") >= 2 else x for x in SPLIT.split(p) if x))
    t = t.assign(core=core, accs=accs).sort_values(["filename", "q_value"]).reset_index(drop=True)
    t["rank"] = t.groupby("filename").cumcount()
    pre = pd.DataFrame({"run": t.filename, "pep": t.core.str.replace(r"[+-][0-9.]+", "", regex=True).str.replace("I", "L"),
                        "z": t.charge.astype(int), "k": t.core.str.count(r"[+-][0-9.]+"),
                        "score": -t["rank"].astype(float), "q": t.q_value, "gq": float("nan"),
                        "prots": t.accs, "ms": t.core})
    groups = {}
    g = glob.glob(os.path.join(d, "*.pg.parquet"))
    if g:
        pg = pd.read_parquet(g[0], columns=["pg_accessions", "grouped_runs", "pg_qvalue", "global_qvalue", "is_decoy"])
        q = pg.pg_qvalue.fillna(pg.global_qvalue)
        pg = pg[~pg.is_decoy & (q <= ALPHA)]
        for accs_, runs in zip(pg.pg_accessions, pg.grouped_runs):
            name = ";".join(a.split("|")[1] if a.count("|") >= 2 else a for a in accs_)
            for r in runs:
                groups.setdefault(r, []).append(name)
    return pre, groups


def quantities(arm_dir, tool):
    """(run, precursor key, quantity) for the tool's accepted target precursors at run q <= ALPHA: andes
    quantity_normalized, DIA-NN Precursor.Normalised, OpenDIA area."""
    import glob
    if tool == "andes":
        t = pd.read_parquet(glob.glob(os.path.join(arm_dir, "*.dia_quant.parquet"))[0],
                            columns=["filename", "peptide", "charge", "proteins", "q_value", "quantity_normalized"])
        t = t[t.q_value <= ALPHA]
        return pd.DataFrame({"run": t.filename, "key": t.peptide + "/" + t.charge.astype(str),
                             "prots": t.proteins.map(lambda p: ";".join(
                                 x.split("|")[1] if x.count("|") >= 2 else x for x in SPLIT.split(p) if x)),
                             "x": t.quantity_normalized})
    if tool == "diann":
        t = pd.read_parquet(os.path.join(arm_dir, "report.parquet"),
                            columns=["Run", "Precursor.Id", "Protein.Ids", "Q.Value", "Precursor.Normalised"])
        t = t[t["Q.Value"] <= ALPHA]
        return pd.DataFrame({"run": t.Run, "key": t["Precursor.Id"], "prots": t["Protein.Ids"].fillna(""),
                             "x": t["Precursor.Normalised"]})
    p = os.path.join(arm_dir, "precursors.tsv")
    f = gzip.open(p + ".gz", "rt") if not os.path.exists(p) else open(p)
    t = pd.read_csv(f, sep="\t", usecols=["run", "sequence", "charge", "proteins", "area", "run_q_value", "decoy"],
                    dtype={"decoy": str, "proteins": str})
    t = t[(t.decoy == "false") & (t.run_q_value <= ALPHA)]
    return pd.DataFrame({"run": t.run, "key": t.sequence + "/" + t.charge.astype(str), "prots": t.proteins.fillna(""),
                         "x": t.area})


def quant(arm_dir, tool, org, expected, cond):
    """Precursor-level ratio accuracy for a mixed-species design with at least 2 runs per condition. Each run's log2
    quantities are centred on the median of the single-species human precursors (the 1:1 species) quantified in every
    run (all human precursors of the run when fewer than 100 are), the same for every
    tool. A precursor counts when it has a quantity in at least 2 runs of each condition; its log2 A/B is the difference
    of the condition means. Reported: per species the count, median log2 A/B, median |log2 A/B - expected|, and the
    median within-condition CV of the linear quantities."""
    import numpy as np
    t = quantities(arm_dir, tool)
    t = t[(t.x > 0) & t.x.notna()].copy()
    t["sp"] = t.prots.map(lambda p: (lambda s: s.pop() if len(s) == 1 else None)(
        {org.get(a, "?") for a in SPLIT.split(p) if a}) if not is_e(p) else None)
    t = t[t.sp.isin(expected)]
    t["c"] = t.run.map(cond)
    t = t[t.c.isin(["A", "B"])]
    t["l"] = np.log2(t.x)
    h = t[t.sp == "Homo sapiens"].pivot_table(index="key", columns="run", values="l", aggfunc="first").dropna()
    centre = h.median() if len(h) >= 100 else t[t.sp == "Homo sapiens"].groupby("run").l.median()
    t["l"] = t.l - t.run.map(centre)
    w = t.pivot_table(index=["key", "sp"], columns="run", values="l", aggfunc="first")
    a = [r for r in w.columns if cond(r) == "A"]
    b = [r for r in w.columns if cond(r) == "B"]
    w = w[(w[a].notna().sum(axis=1) >= 2) & (w[b].notna().sum(axis=1) >= 2)]
    lr = w[a].mean(axis=1) - w[b].mean(axis=1)
    lin = 2 ** w
    cv = pd.concat([lin[a].std(axis=1) / lin[a].mean(axis=1), lin[b].std(axis=1) / lin[b].mean(axis=1)])
    sp = lr.index.get_level_values("sp")
    out = {"runs_A": len(a), "runs_B": len(b), "precursors": int(len(lr)),
           "median_abs_error": float((lr - sp.map(expected)).abs().median()) if len(lr) else None,
           "median_cv": float(cv.median()) if len(cv) else None, "species": {}}
    for s, e in expected.items():
        m = sp == s
        out["species"][s] = {"expected": e, "n": int(m.sum()),
                             "median_log2": float(lr[m].median()) if m.any() else None,
                             "median_abs_error": float((lr[m] - e).abs().median()) if m.any() else None}
    return out


def paired_grid(m, inv, rows):
    """rows: one run's DataFrame with pep, z, k, score, q, e. Same rules as paired.evaluate."""
    best = {}
    for pep, z, k, s, q in rows[~rows.e][["pep", "z", "k", "score", "q"]].itertuples(index=False):
        key = (pep, z, k)
        if key not in best or s > best[key][0]:
            best[key] = (s, q)
    out = []
    for alpha in GRID:
        acc = rows[rows.q <= alpha]
        n_e = int(acc.e.sum())
        n = len(acc)
        one = two = 0
        for pep, z, k, s in acc[acc.e][["pep", "z", "k", "score"]].itertuples(index=False):
            t = inv.get(pep)
            hit = best.get((t, z, k)) if t is not None else None
            if hit is None or hit[1] > alpha:
                one += 1
            elif s > hit[0]:
                two += 1
        out.append({"alpha": alpha, "N": n, "N_E": n_e, "n1": one, "n2": two,
                    "lower": n_e / n if n else None, "combined": n_e * (1 + 1 / R) / n if n else None,
                    "paired": (n_e + one + 2 * two) / n if n else None,
                    "paired_se": math.sqrt(n_e + one + 4 * two) / n if n else None})
    return out


def level(items, ent):
    n = len(items)
    n_e = sum(1 for x in items if ent(x))
    return {"N": n, "N_E": n_e, "N_T": n - n_e, "lower": n_e / n if n else None,
            "combined": n_e * (1 + 1 / R) / n if n else None}


def evaluate(arm_dir, fasta, cache, design=None):
    if fasta not in cache:
        st = {}
        m = paired.pair_map("protein", fasta, st)
        cache[fasta] = (m, {y: x for x, y in m.items()}, organisms(fasta), st)
    m, inv, org, st = cache[fasta]
    import glob
    if os.path.exists(os.path.join(arm_dir, "report.parquet")):
        tool = "diann"
    elif glob.glob(os.path.join(arm_dir, "*.dia_quant.parquet")):
        tool = "andes"
    else:
        tool = "opendia"
    pre, groups = {"diann": load_diann, "andes": load_andes, "opendia": load_opendia}[tool](arm_dir)
    pre = pre.copy()
    pre["e"] = pre.prots.map(is_e)
    native = pre[pre.q <= ALPHA].drop_duplicates(["run", "ms", "z"])
    # Collapse to one row per (run, key): a precursor may appear with several rows only if a tool reports duplicates.
    pre = pre.sort_values("score", ascending=False).drop_duplicates(["run", "pep", "z", "k"])
    res = {"arm": os.path.basename(arm_dir.rstrip("/")), "tool": tool,
           "label": os.path.basename(os.path.dirname(arm_dir.rstrip("/"))), "fasta": os.path.basename(fasta),
           "pair_map": len(m), **{"map_" + k: v for k, v in st.items()},
           "time": arm_time(arm_dir), "runs": {}}
    for run, rows in pre.groupby("run"):
        acc = rows[rows.q <= ALPHA]
        tgt = acc[~acc.e]
        uniq = acc[~acc.prots.str.contains(";|,", regex=True)]
        sp = defaultdict(int)
        for p in tgt.prots:
            names = {org.get(a, "?") for a in SPLIT.split(p) if a}
            sp[" / ".join(sorted(names)) if len(names) > 1 else (names.pop() if names else "?")] += 1
        peps = acc.groupby("pep").e.all()
        res["runs"][run] = {
            "precursor": level(list(acc.itertuples(index=False)), lambda x: x.e),
            "precursor_paired": paired_grid(m, inv, rows),
            "precursor_native": level(list(native[native.run == run].itertuples(index=False)), lambda x: x.e),
            "precursor_global_q": int(((rows.gq <= ALPHA) & ~rows.e).sum()),
            "peptide": level(list(peps.items()), lambda x: x[1]),
            "protein": level(sorted(set(uniq.prots)), lambda x: x.endswith(LABEL)),
            "protein_group": level(groups.get(run, []), is_e),
            "species_precursors": dict(sorted(sp.items(), key=lambda kv: -kv[1])),
        }
    if design:
        expected, a_tag, b_tag = design
        tags = lambda t: (t,) if isinstance(t, str) else t
        cond = lambda r: "A" if any(x in r for x in tags(a_tag)) else ("B" if any(x in r for x in tags(b_tag)) else None)
        res["quant"] = quant(arm_dir, tool, org, expected, cond)
    return res


# Mixed-species designs: expected log2 A/B per organism and the run-name tag (or tuple of tags) of each condition.
# pxd002952: LFQbench HYE124 (Navarro et al., Nat Biotechnol 2016), TripleTOF 6600 32 fixed windows; A = 65% human,
# 30% yeast, 5% E. coli and B = 65/15/20, runs from the LFQbench FSWE configuration.
DESIGNS = {
    "pxd028735": ({"Homo sapiens": 0.0, "Saccharomyces cerevisiae": 1.0, "Escherichia coli": -2.0},
                  "Condition_A", "Condition_B"),
    "pxd046444": ({"Homo sapiens": 0.0, "Saccharomyces cerevisiae": -3.17, "Escherichia coli": 3.17},
                  "E45H50Y5", "E5H50Y45"),
    "pxd002952": ({"Homo sapiens": 0.0, "Saccharomyces cerevisiae": 1.0, "Escherichia coli": -2.0},
                  ("I150211_002", "I150211_004", "I150211_006"), ("I150211_003", "I150211_005", "I150211_007")),
}


if __name__ == "__main__":
    out, args = sys.argv[1], sys.argv[2:]
    cache, res = {}, []
    for spec in [args[i:i + 3] for i in range(0, len(args), 3)]:
        arm, fasta, design = spec[0], spec[1], DESIGNS.get(spec[2]) if len(spec) > 2 else None
        r = evaluate(arm, fasta, cache, design)
        res.append(r)
        for run, v in r["runs"].items():
            g = next(x for x in v["precursor_paired"] if x["alpha"] == ALPHA)
            print(f"{r['arm']:16s} {run[:60]:60s} prec {v['precursor']['N_T']:7d} pep {v['peptide']['N_T']:7d} "
                  f"prot {v['protein']['N_T']:6d} pg {v['protein_group']['N_T']:6d} | FDP prec lower "
                  f"{v['precursor']['lower']:.4f} comb {v['precursor']['combined']:.4f} paired {g['paired']:.4f} "
                  f"| pg comb {(v['protein_group']['combined'] or 0):.4f}")
        print(f"{r['arm']:16s} time {r['time']}")
        if "quant" in r:
            qd = r["quant"]
            print(f"{r['arm']:16s} quant n {qd['precursors']} |err| {qd['median_abs_error']} cv {qd['median_cv']} "
                  + " ".join(f"{s.split()[0]} {v['n']} {v['median_log2']}" for s, v in qd["species"].items()))
    json.dump(res, open(out, "w"), indent=1)
