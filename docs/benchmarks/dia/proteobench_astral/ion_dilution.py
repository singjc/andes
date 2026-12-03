"""ion_dilution.py <quant_dir> <dia_quant.parquet> [<diann report.parquet>]: per-ion error along the
matrix-matched calibration curve of dilution.py (PXD042704, light HeLa diluted into SILAC-heavy
HeLa), from the per-ion columns of the pass-2 tables (schema 1.6).

Joins every run's pass-2 target rows to the reported rows of <dia_quant.parquet> (ion_arms.py's
match), labels each ion b or y (singly to triply charged, 0.02 Th) and computes, per precursor,
ion and point c, the per-ion error e = mean log2 area at c - mean log2 area at 100 % - log2(c/100)
(at least 2 of 3 runs at both points). Prints the median e and |e| of the ions that the quantity
sums (the six most intense predicted ions), split by ion type, precursor charge, ion rank, own
share in the window's mixture and co-elution correlation. Then rebuilds the precursor quantity
under ion_arms.py's ion rules (per_precursor) and these, and scores each with dilution.py's
error, on all precursors and on those DIA-NN also quantifies at that point:

  own      the six most intense predicted ions, each ion's area times its own share (NaN
           share counts as 1)
  ownsel6  the six most intense predicted ions whose median own share over the runs is >= 0.5
  y6       the six most intense predicted y ions (a diagnostic for the light b ions that the
           heavy twin shares; not a candidate rule)
  raw6     the six most intense predicted ions without background subtraction (area plus
           ion_arms.WINDOW_CYCLES x background)
  obsK     the K ions (of all, or of the six summed: obsKof6) with the largest median observed
           log2 area over the precursor's runs

With --quick the per-ion tables and ion_arms.py's rules are skipped.
"""
import os
import re
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dilution as dl  # noqa: E402
from error_budget import key_of_andes  # noqa: E402
from ion_arms import WINDOW_CYCLES, match_rows, pass2_path, per_precursor  # noqa: E402

COLS = ["quant_ion_area", "quant_ion_corr", "quant_ion_mz", "quant_ion_own", "quant_ion_background"]
TOP = 6
POINTS = (25.0, 50.0, 70.0)
PROTON = 1.007276
WATER = 18.010565
RES = dict(G=57.02146, A=71.03711, S=87.03203, P=97.05276, V=99.06841, T=101.04768, C=103.00919,
           L=113.08406, I=113.08406, N=114.04293, D=115.02694, Q=128.05858, K=128.09496, E=129.04259,
           M=131.04049, H=137.05891, F=147.06841, R=156.10111, Y=163.06333, W=186.07931)
CAM = 57.02146


def residues(peptide):
    core = re.sub(r"^[A-Z-]\.|\.[A-Z-]$", "", peptide)
    toks = re.findall(r"([A-Z])((?:[+-][0-9.]+)*)", core)
    explicit_cam = "C+57" in core
    out = []
    for aa, mods in toks:
        m = RES[aa] + sum(float(x) for x in re.findall(r"[+-][0-9.]+", mods))
        if aa == "C" and not explicit_cam:
            m += CAM
        out.append(m)
    return np.array(out)


def ion_types(peptide, mzs):
    r = residues(peptide)
    b = np.cumsum(r)[:-1]
    y = np.cumsum(r[::-1])[:-1] + WATER
    lab = []
    for mz in mzs:
        t = "other"
        for z in (1, 2, 3):
            n = mz * z - z * PROTON
            if np.abs(b - n).min() < 0.02 * z:
                t = "b"
                break
            if np.abs(y - n).min() < 0.02 * z:
                t = "y"
                break
        lab.append(t)
    return lab


def load(qdir, rep):
    parts = []
    for stem in sorted(rep.filename.unique()):
        rows = rep[rep.filename == stem]
        path = pass2_path(qdir, stem)
        cols = ["peptide", "charge", "decoy", "quant_frag"] + COLS
        if "xfer" in pq.read_schema(path).names:
            cols.append("xfer")
        t = pq.read_table(path, columns=cols)
        t = t.filter(pa.compute.invert(t["decoy"])).to_pandas()
        m = match_rows(t, rows)
        m["filename"] = stem
        parts.append(m[["filename", "peptide", "charge"] + COLS])
        print(f"{stem}: {len(rows)} rows, {len(m)} joined", flush=True)
    d = pd.concat(parts, ignore_index=True)
    d["key"] = key_of_andes(d)
    return d


def long_ions(d):
    n = d.quant_ion_area.map(len)
    rows = d.loc[d.index.repeat(n), ["key", "filename", "peptide"]].reset_index(drop=True)
    rows["ion"] = np.concatenate([np.arange(k) for k in n])
    for c in COLS:
        rows[c[10:]] = np.concatenate([np.asarray(v, float) for v in d[c]])
    types = {}
    for pep, g in d.groupby("peptide", sort=False):
        types[pep] = ion_types(pep, g.quant_ion_mz.iloc[0])
    rows["type"] = [types[p][i] if i < len(types[p]) else "other" for p, i in zip(rows.peptide, rows.ion)]
    rows["point"] = rows.filename.map(dl.point_of)
    rows["z"] = rows.key.str.rsplit("/", n=1).str[1].astype(int)
    return rows.drop(columns=["peptide"])


def ion_errors(ions):
    t = ions[ions.area > 0].assign(l=lambda x: np.log2(x.area))
    g = t.groupby(["key", "ion", "point"]).l
    mean, n = g.mean().unstack(), g.count().unstack()
    meta = ions.groupby(["key", "ion"]).agg(type=("type", "first"), z=("z", "first"),
                                            own=("own", "median"), corr=("corr", "median"))
    out = {}
    for c in POINTS:
        ok = (n[c] >= dl.MIN_RUNS) & (n[100.0] >= dl.MIN_RUNS)
        e = (mean[c] - mean[100.0] - np.log2(c / 100.0))[ok]
        out[c] = meta.loc[e.index].assign(e=e)
    return out


def show_ions(e, keep):
    for c, t in e.items():
        t = t[t.index.get_level_values("ion") < TOP]
        t = t[t.index.get_level_values("key").isin(keep[c])] if keep else t
        print(f"\n{c:g} %: {len(t)} ions of {t.index.get_level_values('key').nunique()} precursors  "
              f"median e {t.e.median():+.3f} |e| {t.e.abs().median():.3f}")
        own = pd.cut(t.own.fillna(1.0), [-1, 0.5, 0.9, 0.999, 2], labels=["<.5", ".5-.9", ".9-1", "1"])
        corr = pd.cut(t["corr"], [-2, 0.5, 0.8, 0.9, 0.95, 2], labels=["<.5", ".5-.8", ".8-.9", ".9-.95", ">.95"])
        rank = pd.Series(t.index.get_level_values("ion"), index=t.index)
        for name, by in (("type", t.type), ("z x type", t.z.astype(str) + t.type), ("rank", rank),
                         ("own", own), ("corr", corr)):
            s = t.e.groupby(by, observed=True).agg(["count", "median", lambda x: x.abs().median()])
            s = s[s["count"] >= 200]
            cells = "  ".join(f"{k}: n {int(r['count'])} {r['median']:+.3f}/{r['<lambda_0>']:.3f}" for k, r in s.iterrows())
            print(f"  {name:9s} {cells}")


def cross_run_arms(d):
    """ion_arms.per_precursor's arms, each a (key, filename, q) frame."""
    out, keys, files = {}, [], []
    for key, g in d.groupby("key", sort=False):
        n_ions = max(len(v) for v in g.quant_ion_area)
        if n_ions == 0:
            continue
        a = np.full((len(g), n_ions), np.nan)
        c, b = a.copy(), a.copy()
        for i, (ar, co, bg) in enumerate(zip(g.quant_ion_area, g.quant_ion_corr, g.quant_ion_background)):
            a[i, : len(ar)], c[i, : len(co)], b[i, : len(bg)] = ar, co, bg
        keys.extend([key] * len(g))
        files.extend(g.filename.values)
        for arm, v in per_precursor(a, c, b).items():
            out.setdefault(arm, []).append(v)
    frames = {}
    for k, v in out.items():
        t = pd.DataFrame({"key": keys, "filename": files, "q": np.concatenate(v)})
        frames[k] = t[t.q > 0]
    return frames


def arms(ions):
    a = ions.copy()
    a["pos"] = a.area > 0
    top = a.ion < TOP
    a["own1"] = a.own.fillna(1.0)
    mown = a.groupby(["key", "ion"]).own1.transform("median")
    a["oksel"] = mown >= 0.5
    a["selrank"] = a.ion.where(a.oksel).groupby([a.key, a.filename]).rank(method="first")
    a["yrank"] = a.ion.where(a.type == "y").groupby([a.key, a.filename]).rank(method="first")
    def summed(mask, w=None):
        v = a.area.where(mask & a.pos, 0.0) * (1.0 if w is None else w)
        s = v.groupby([a.key, a.filename]).sum()
        return s.where(s > 0)
    out = {"top6": summed(top), "own": summed(top, a.own1.clip(0, 1)), "ownsel6": summed(a.selrank <= TOP),
           "y6": summed(a.yrank <= TOP)}
    med = np.log2(a.area.where(a.pos)).groupby([a.key, a.ion]).transform("median")
    a["obsrank"] = med.groupby(a.key).rank(method="dense", ascending=False)
    a["obsrank6"] = med.where(top).groupby(a.key).rank(method="dense", ascending=False)
    for k in (1, 2, 3, 4, 6):
        out[f"obs{k}"] = summed(a.obsrank <= k)
        out[f"obs{k}of6"] = summed(a.obsrank6 <= k)
    raw = (a.area.where(a.pos, 0.0) + WINDOW_CYCLES * a.background.fillna(0.0)).where(top & a.area.notna(), 0.0)
    s = raw.groupby([a.key, a.filename]).sum()
    out["raw6"] = s.where(s > 0)
    res = {}
    for k, s in out.items():
        s = s.dropna().reset_index()
        s.columns = ["key", "filename", "q"]
        res[k] = s
    return res


def main():
    quick = "--quick" in sys.argv
    argv = [x for x in sys.argv if x != "--quick"]
    qdir, src = argv[1:3]
    rep = pq.read_table(src).to_pandas()
    d = load(qdir, rep)
    ions = long_ions(d)
    print(f"ions: {len(ions)}, types {ions[ions.ion < TOP].type.value_counts().to_dict()}", flush=True)
    dn = None
    keep = {}
    if len(argv) > 3:
        dn, _ = dl.errors(dl.diann(argv[3]))
        keep = {c: set(dn["e"][c].index) for c in POINTS}
    every = {}
    if not quick:
        show_ions(ion_errors(ions), keep)
        print()
        every = cross_run_arms(d)
    del d
    every.update(arms(ions))
    for name, t in every.items():
        e, _ = dl.errors(t)
        cells = []
        for c in POINTS:
            x = e["e"][c]
            s = f"{c:g}%: n {len(x)} {x.median():+.3f}/{x.abs().median():.3f}"
            if keep:
                k = x.index.intersection(dn["e"][c].index)
                s += f" shared {len(k)} {x[k].median():+.3f}/{x[k].abs().median():.3f} (DIA-NN {dn['e'][c][k].abs().median():.3f})"
            cells.append(s)
        print(f"{name:8s} " + " | ".join(cells), flush=True)


if __name__ == "__main__":
    main()
