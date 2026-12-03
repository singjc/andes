"""ms1_weight.py <dia_quant.parquet>...: fragment x MS1 weight that minimises the error on the fragment's scale.

Deviations from each precursor's mean over runs hold signal and noise. Noise comes from replicate
groups (runs split in two groups of equal size that maximise within-group correlation, no labels).
Signal = total - noise. MS1's compression relative to the fragment, r = S_FM / S_FF, adds the bias
w^2 (r-1)^2 S_FF to the noise of the mix, so w = (vF - c) / (vF + vM - 2c + (r-1)^2 S_FF).
MS1 signal variance not explained by the fragment's, vE = S_MM - S_FM^2 / S_FF, is error that
repeats within a group (interference that differs between conditions); the last weight adds it.
"""
import itertools
import re
import sys

import numpy as np
import pyarrow.parquet as pq


def wide(e, centre=True):
    """Log2 fragment and MS1 quantities (precursor x run) of the precursors with both in every
    run, each run centred on its median unless `centre` is false (a dilution series, where every
    precursor changes with the run)."""
    e = e[(e.quantity > 0) & (e.quantity_ms1 > 0)]
    k = e.peptide + "/" + e.charge.astype(str)
    F = np.log2(e.assign(k=k).pivot_table(index="k", columns="filename", values="quantity", aggfunc="first"))
    M = np.log2(e.assign(k=k).pivot_table(index="k", columns="filename", values="quantity_ms1", aggfunc="first"))
    idx = F.dropna().index.intersection(M.dropna().index)
    F, M = F.loc[idx], M.loc[idx]
    if not centre:
        return F, M
    return F - F.median(axis=0), M - M.median(axis=0)


def groups_by(F, pattern):
    """Replicate groups from the run names: runs whose names give the same first capture of the
    regular expression `pattern` form one group (a design the benchmark states, not inferred)."""
    keys = [re.search(pattern, str(c)).group(1) for c in F.columns]
    return [[i for i, k in enumerate(keys) if k == u] for u in sorted(set(keys))]


def nearest_pairs(F):
    """Replicate pairs without labels: each run with the other run whose fragment deviations
    correlate best with its own (each pair once). A study of any size and design gets a noise
    estimate as long as most runs have a replicate."""
    C = np.corrcoef(F.sub(F.mean(axis=1), axis=0).values.T)
    np.fill_diagonal(C, -np.inf)
    return sorted({tuple(sorted((i, int(np.argmax(C[i]))))) for i in range(C.shape[0])})


def replicate_groups(F):
    """The split of the runs into two equal groups that maximises the within-group correlation of
    the fragment deviations."""
    n = F.shape[1]
    C = np.corrcoef(F.sub(F.mean(axis=1), axis=0).values.T)
    best = None
    for g in itertools.combinations(range(n), n // 2):
        if 0 not in g:
            continue
        h = [i for i in range(n) if i not in g]
        s = np.mean([C[i, j] for a in (g, h) for i in a for j in a if i < j])
        if best is None or s > best[0]:
            best = (s, list(g), h)
    return [best[1], best[2]]


def infer(F, M, groups):
    """The variance terms and the three weights of the module doc, as a dict."""
    runs = list(F.columns)
    n = len(runs)
    dF = F.sub(F.mean(axis=1), axis=0)
    dM = M.sub(M.mean(axis=1), axis=0)

    def cov(a, b):
        return float(np.mean(a * b))

    nf, nm, nc = [], [], []
    for g in groups:
        cols = [runs[i] for i in g]
        f = F[cols].sub(F[cols].mean(axis=1), axis=0).values.ravel()
        m = M[cols].sub(M[cols].mean(axis=1), axis=0).values.ravel()
        k = len(g) / (len(g) - 1)
        nf.append(cov(f, f) * k); nm.append(cov(m, m) * k); nc.append(cov(f, m) * k)
    size = [len(g) for g in groups]
    s2F, s2M, s2c = [float(np.average(x, weights=size)) for x in (nf, nm, nc)]
    a, b = dF.values.ravel(), dM.values.ravel()
    tF, tM, tc = cov(a, a), cov(b, b), cov(a, b)
    q = (n - 1) / n
    SFF, SMM, SFM = tF - q * s2F, tM - q * s2M, tc - q * s2c
    r = SFM / SFF
    vE = SMM - SFM ** 2 / SFF
    return {
        "n": len(F), "vF": s2F, "vM": s2M, "c": s2c, "SFF": SFF, "SMM": SMM, "SFM": SFM, "r": r, "vE": vE,
        "w_noise": (s2F - s2c) / (s2F + s2M - 2 * s2c),
        "w_comp": (s2F - s2c) / (s2F + s2M - 2 * s2c + (r - 1) ** 2 * SFF),
        "w": q * (s2F - s2c) / (q * (s2F + s2M - 2 * s2c) + (r - 1) ** 2 * SFF + vE),
    }


def main():
    for src in sys.argv[1:]:
        e = pq.read_table(src, columns=["filename", "peptide", "charge", "quantity", "quantity_ms1"]).to_pandas()
        F, M = wide(e)
        runs = list(F.columns)
        groups = replicate_groups(F)
        print(src.split("/")[-1], "groups:", [[runs[i][-12:] for i in g] for g in groups])
        d = infer(F, M, groups)
        print(f"  precursors {d['n']}  noise vF {d['vF']:.4f} vM {d['vM']:.4f} c {d['c']:.4f}  "
              f"signal SFF {d['SFF']:.4f} SMM {d['SMM']:.4f} SFM {d['SFM']:.4f}")
        print(f"  r = SFM/SFF {d['r']:.3f}   sqrt(SMM/SFF) {np.sqrt(max(d['SMM'], 0) / d['SFF']):.3f}")
        print(f"  w noise-only {d['w_noise']:.3f}   w with compression {d['w_comp']:.3f}")
        print(f"  MS1 between-group error not shared with the fragment {d['vE']:.4f}   w with it {d['w']:.3f}")


if __name__ == "__main__":
    main()
