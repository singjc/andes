"""Offline screen of peak-choice rules on the exp/dia-multipeak2 candidate dump, with decoys.

Usage: peak_choice_screen.py DUMP_DIR DIANN_REPORT OUT_JSON [PIN_GLOB ENTRAPMENT_TAG]

DIANN_REPORT may be "-" (no DIA-NN columns). With PIN_GLOB and ENTRAPMENT_TAG, the proteins of
each peptide are read from the searches' PINs, and each arm reports its accepted entrapment
targets E and the combined entrapment FDP 2E/N (entrapment-to-real ratio 1).

DUMP_DIR holds `<run>.r0.nom.tsv` and `<run>.r0.cand.f32` per run, written by pass 2 with
ANDES_EXP_CAND_DUMP (exp/dia-multipeak2): every nominee (targets and decoys) with its
presence-LLR apex (candidate 0, the production row) and up to 4 consensus peaks, each with the
full pass-2 column vector.

Every arm is scored by the same proxy: a semi-supervised linear discriminant on the pass-2
columns (targets at q <= 1 % against all decoys, 3 iterations, as in Percolator and
mProphet), cross-fitted on 3 folds by stripped sequence and pooled over the study's runs.
Scores are put on each fold's decoy scale, and q-values come from target-decoy counts per run.
Arms:

  apex        candidate 0 only (the production choice).
  ssl_max     every candidate scored by the discriminant, the best per nominee kept, in
              training and in testing (targets and decoys alike, mProphet's peak-group rule).
  ssl_max_run ssl_max fitted on each run alone, as pass 2 of a single search could do it.
  sel_pooled  the previous selector (confident targets' candidate within 2 cycles of the
              nominating scan against every decoy candidate) fitted on all the study's runs
              together instead of one run, then scored like apex.

The proxy leaves out the pass-1 PIN columns and the joint-model columns of the real rescoring,
so its counts are not the pipeline's; it only ranks the arms against each other. Agreement
with DIA-NN is reported for orientation and is not identity truth.
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from error_budget import key_of_andes  # noqa: E402

HEAD = 5
DROP = {"p2_shared", "p2_lone", "p2_lone_gap", "p2_ok", "p2_rtstar"}
FOLDS = 3
ITERS = 3
Q = 0.01
CONFIDENT_LLR = 15.0
REACH = 2
RIDGE = 1e-3
SAME_CYCLES = 2


def load(dump_dir):
    noms, cands = [], []
    for path in sorted(glob.glob(os.path.join(dump_dir, "*.r0.nom.tsv"))):
        run = os.path.basename(path)[:-len(".r0.nom.tsv")]
        with open(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")
        columns = header[-1].split("=", 1)[1].split(",")
        n = pd.read_csv(path, sep="\t", skiprows=1, header=None, names=header[:-1],
                        dtype={"peptide": str, "spec_id": str})
        c = np.fromfile(path[:-len(".nom.tsv")] + ".cand.f32", dtype="<f4").reshape(-1, HEAD + len(columns))
        n["run"] = run
        cands.append((run, c))
        noms.append(n)
        print(f"{run}: {len(n)} nominees, {len(c)} candidates", flush=True)
    return noms, cands, columns


def lda(xp, xn):
    mp, mn = xp.mean(0), xn.mean(0)
    s = np.cov(xp, rowvar=False) * (len(xp) - 1) + np.cov(xn, rowvar=False) * (len(xn) - 1)
    s /= len(xp) + len(xn) - 2
    s += RIDGE * np.eye(len(s)) * np.trace(s) / len(s)
    return np.linalg.solve(s, mp - mn)


def best_of(score, owner, n_owner):
    best = np.full(n_owner, -np.inf)
    np.maximum.at(best, owner, score)
    pick = np.full(n_owner, -1)
    hit = (score >= best[owner]) & np.isfinite(score)
    pick[owner[hit]] = np.nonzero(hit)[0]
    return best, pick


def tdc_q(score, decoy):
    o = np.argsort(-score, kind="stable")
    d = np.cumsum(decoy[o])
    t = np.cumsum(~decoy[o])
    q = np.minimum.accumulate((d / np.maximum(t, 1))[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = q
    return out


def ssl(x, owner, decoy, fold, init, allowed, label):
    """Cross-fitted semi-supervised discriminant; returns per-nominee score and chosen row."""
    n_own = len(decoy)
    score_all = np.full(n_own, -np.inf)
    pick_all = np.full(n_own, -1)
    rfold = fold[owner]
    for f in range(FOLDS):
        tr = allowed & (rfold != f)
        te = allowed & (rfold == f)
        s = np.where(tr, init, -np.inf)
        for it in range(ITERS):
            best, pick = best_of(s, owner, n_own)
            ok = (fold != f) & (pick >= 0)
            q = tdc_q(best[ok], decoy[ok])
            rows = pick[ok]
            pos = rows[(~decoy[ok]) & (q <= Q)]
            neg = rows[decoy[ok]]
            w = lda(x[pos].astype(np.float64), x[neg].astype(np.float64))
            s = np.where(tr, x @ w, -np.inf)
        st = np.where(te, x @ w, -np.inf)
        best, pick = best_of(st, owner, n_own)
        sel = (fold == f) & (pick >= 0)
        d = best[sel & decoy]
        best = (best - np.median(d)) / (np.std(d) + 1e-9)
        score_all[sel] = best[sel]
        pick_all[sel] = pick[sel]
        print(f"  {label} fold {f}: {len(pos)} positives, {len(neg)} negatives", flush=True)
    return score_all, pick_all


def pin_proteins(pin_glob):
    out = {}
    for path in sorted(glob.glob(pin_glob)):
        with open(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            ip = header.index("Peptide")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) > ip + 1 and f[ip] not in out:
                    out[f[ip]] = f[ip + 1:]
    return out


def main():
    dump_dir, rep, out = sys.argv[1:4]
    pin_glob, tag = (sys.argv[4], sys.argv[5]) if len(sys.argv) > 5 else (None, None)
    noms, cands, columns = load(dump_dir)
    feats = [i for i, c in enumerate(columns) if c not in DROP]
    names = [columns[i] for i in feats]
    nom = pd.concat(noms, ignore_index=True)
    base = np.cumsum([0] + [len(n) for n in noms[:-1]])
    owner = np.concatenate([c[:, 0].astype(np.int64) + b for (_, c), b in zip(cands, base)])
    cidx = np.concatenate([c[:, 1] for _, c in cands]).astype(np.int64)
    cyc = np.concatenate([c[:, 2] for _, c in cands])
    crt = np.concatenate([c[:, 3] for _, c in cands])
    near = np.concatenate([c[:, 4] for _, c in cands])
    raw = np.concatenate([c[:, HEAD:] for _, c in cands])
    ok0 = raw[cidx == 0, columns.index("p2_ok")] > 0
    del cands
    x = raw[:, feats].astype(np.float32)
    del raw
    x[~np.isfinite(x)] = 0
    ie = names.index("p2_rterr")
    x = np.hstack([x, np.abs(x[:, [ie]]), x[:, [ie]] ** 2])
    names += ["abs_rterr", "rterr2"]
    decoy = nom.decoy.to_numpy().astype(bool)
    keep = ok0 & (nom.xfer.to_numpy() == 0)
    allowed = keep[owner]
    d_rows = decoy[owner] & allowed
    mu, sd = x[d_rows].mean(0), x[d_rows].std(0) + 1e-9
    x = (x - mu) / sd
    x = np.hstack([x, np.ones((len(x), 1), np.float32)])
    stripped = nom.peptide.str.replace(r"^[A-Z-]\.|\.[A-Z-]$", "", regex=True).str.replace(r"[^A-Z]", "", regex=True)
    fold = (pd.util.hash_pandas_object(stripped, index=False).to_numpy() % FOLDS).astype(np.int64)
    p2llr = (x[:, names.index("p2_llr")]).astype(np.float64)
    ncand = np.bincount(owner, minlength=len(nom))
    print(f"study: {keep.sum()} nominees kept ({decoy[keep].sum()} decoys), mean candidates "
          f"targets {ncand[keep & ~decoy].mean():.2f} decoys {ncand[keep & decoy].mean():.2f}", flush=True)

    arms = {}
    arms["apex"] = ssl(x, owner, decoy, fold, p2llr, allowed & (cidx == 0), "apex")
    arms["ssl_max"] = ssl(x, owner, decoy, fold, p2llr, allowed, "ssl_max")
    run_codes = pd.factorize(nom.run)[0]
    sr, pr = np.full(len(nom), -np.inf), np.full(len(nom), -1)
    for r in np.unique(run_codes):
        s, p = ssl(x, owner, decoy, fold, p2llr, allowed & (run_codes[owner] == r), f"ssl_max_run{r}")
        m = run_codes == r
        sr[m], pr[m] = s[m], p[m]
    arms["ssl_max_run"] = (sr, pr)
    conf = keep & ~decoy & (nom.dia_llr.to_numpy() > CONFIDENT_LLR)
    sel_pick = np.full(len(nom), -1)
    for f in range(FOLDS):
        tr = fold[owner] != f
        cand_pos = conf[owner] & tr & (near >= 0) & (np.abs(cyc - near) <= REACH)
        dist = np.where(cand_pos, np.abs(cyc - near), np.inf)
        bd, bp = best_of(-dist, owner, len(nom))
        pos = bp[(bp >= 0) & np.isfinite(bd)]
        neg = np.nonzero(d_rows & tr)[0]
        w = lda(x[pos].astype(np.float64), x[neg].astype(np.float64))
        te = allowed & (fold[owner] == f)
        _, pk = best_of(np.where(te, x @ w, -np.inf), owner, len(nom))
        sel_pick[fold == f] = pk[fold == f]
        print(f"  sel_pooled fold {f}: {len(pos)} positives, {len(neg)} negatives", flush=True)
    chosen = np.zeros(len(x), bool)
    chosen[sel_pick[sel_pick >= 0]] = True
    arms["sel_pooled"] = ssl(x, owner, decoy, fold, p2llr, allowed & chosen, "sel_pooled")

    nom["key"] = key_of_andes(nom)
    if rep == "-":
        ref_rt = np.full(len(nom), np.nan)
    else:
        dn = pq.read_table(rep, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence",
                                         "Precursor.Charge", "RT"]).to_pandas()
        dn = dn[dn["Q.Value"] <= Q].copy()
        dn["key"] = (dn["Stripped.Sequence"] + "/" + dn["Modified.Sequence"].str.count("UniMod:35").astype(str)
                     + "/" + dn["Precursor.Charge"].astype(str))
        dn_rt = dn.drop_duplicates(["Run", "key"]).set_index(["Run", "key"]).RT
        nk = pd.MultiIndex.from_arrays([nom.run, nom.key])
        ref_rt = dn_rt.reindex(nk).to_numpy()
    in_dn = np.isfinite(ref_rt)
    entrap = np.zeros(len(nom), bool)
    if pin_glob:
        prot = pin_proteins(pin_glob)
        def is_entrap(pep):
            ps = [p for p in prot.get(pep, []) if p.strip()]
            return bool(ps) and all(tag in p for p in ps)
        entrap = nom.peptide.map(is_entrap).to_numpy().astype(bool)
        print(f"entrapment: {int((entrap & ~decoy & keep).sum())} of {int((~decoy & keep).sum())} target nominees", flush=True)
    dcyc = {}
    for run in nom.run.unique():
        r = (nom.run.to_numpy() == run)[owner] & (cidx > 0)
        o = owner[r]
        r0 = np.nonzero((cidx == 0))[0]
        first = np.full(len(nom), -1)
        first[owner[r0]] = r0
        dc = np.abs(cyc[r] - cyc[first[o]])
        dr = np.abs(crt[r] - crt[first[o]])
        g = dc > 0
        dcyc[run] = float(np.median(dr[g] / dc[g])) if g.any() else 0.01
    cyc_n = nom.run.map(dcyc).to_numpy()

    result = {"names": names, "nominees": int(keep.sum()), "runs": {}, "arms": {}}
    apex_pick = arms["apex"][1]
    for arm, (score, pick) in arms.items():
        per_run, n_all, n_dn, n_same, n_dn_same, moved, n_e = {}, 0, 0, 0, 0, 0, 0
        for run in sorted(nom.run.unique()):
            m = (nom.run.to_numpy() == run) & keep & np.isfinite(score)
            q = tdc_q(score[m], decoy[m])
            acc = np.nonzero(m)[0][(q <= Q) & ~decoy[m]]
            ok = acc[pick[acc] >= 0]
            rt = crt[pick[ok]]
            same = np.abs(rt - ref_rt[ok]) <= SAME_CYCLES * cyc_n[ok]
            per_run[run] = int(len(acc))
            n_all += len(acc)
            n_dn += int(in_dn[acc].sum())
            n_same += int(same.sum())
            moved += int((cidx[pick[ok]] != 0).sum())
            d_ok = in_dn[ok]
            n_dn_same += int(same[d_ok].sum())
            n_e += int(entrap[acc].sum())
        result["arms"][arm] = {"accepted_1pct": n_all, "per_run": per_run, "in_diann_1pct": n_dn,
                               "on_diann_peak": n_dn_same, "accepted_off_apex": moved}
        if pin_glob:
            result["arms"][arm]["entrapment"] = n_e
            result["arms"][arm]["fdp_combined"] = 2 * n_e / max(n_all, 1)
        print(arm, json.dumps(result["arms"][arm]), flush=True)
    t_dn = keep & ~decoy & in_dn
    a0 = apex_pick[t_dn]
    result["diann_targets_nominated"] = int(t_dn.sum())
    result["apex_on_diann_peak"] = int((np.abs(crt[a0[a0 >= 0]] - ref_rt[t_dn][a0 >= 0])
                                        <= SAME_CYCLES * cyc_n[t_dn][a0 >= 0]).sum())
    with open(out, "w") as fh:
        json.dump(result, fh, indent=1)


if __name__ == "__main__":
    main()
