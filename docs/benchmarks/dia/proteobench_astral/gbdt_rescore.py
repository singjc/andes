"""gbdt_rescore.py <finalize pin> <percolator target psms> <percolator decoy psms> <diann report.parquet> [run]:
offline check of whether a non-linear learned score separates targets from decoys better than the
linear Percolator score finalize uses, on one run's finalize PIN.

Both learned scores are trained the same semi-supervised way (as Percolator/mokapot): positives
are the targets at q <= 1 % under the current score, negatives all decoys; 3 folds split by
stripped peptide, each fold scored by a model trained on the other two; 3 rounds, starting from
the Percolator score. Arms: "logreg" (standardised features, logistic regression; the in-house
linear baseline) and "gbdt" (sklearn HistGradientBoostingClassifier). q = decoys / targets above a
score over the best row per precursor (stripped peptide with mods, charge). This is target-decoy
only: a gain needs an entrapment check before any claim."""
import sys, numpy as np, pandas as pd, pyarrow.parquet as pq
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

TRAIN_Q = 0.01
FOLDS = 3
ROUNDS = 3


def read_pin(path):
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
    n = len(head)
    import subprocess
    cut = subprocess.Popen(["cut", f"-f1-{n - 1}", path], stdout=subprocess.PIPE)
    d = pd.read_csv(cut.stdout, sep="\t", header=0, low_memory=False)
    cut.wait()
    d.columns = head[: n - 1]
    meta = {"SpecId", "Label", "ScanNr", "Peptide", "Proteins", "FileName"}
    feats = [c for c in head[: n - 1] if c not in meta]
    for c in feats + ["Label"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d[feats] = d[feats].fillna(0.0)
    return d, feats


def qvals(score, decoy):
    o = np.argsort(-score, kind="stable")
    dec = decoy[o].astype(float)
    t = np.cumsum(1 - dec)
    dd = np.cumsum(dec)
    q = dd / np.maximum(t, 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = q
    return out


def best_per_precursor(d, score):
    d = d.assign(s=score)
    d = d.sort_values("s", ascending=False).drop_duplicates(["prec", "decoy"])
    return d


def count(d, score, at=0.01):
    b = best_per_precursor(d, score)
    q = qvals(b.s.to_numpy(), b.decoy.to_numpy())
    return b[(q <= at) & (~b.decoy.to_numpy())].prec


def fit_round(d, feats, score, kind, fold):
    q = qvals(score, d.decoy.to_numpy())
    pos = (~d.decoy.to_numpy()) & (q <= TRAIN_Q)
    neg = d.decoy.to_numpy()
    X = d[feats].to_numpy(dtype=np.float32)
    new = np.empty(len(d))
    for k in range(FOLDS):
        tr = (fold != k) & (pos | neg)
        te = fold == k
        if kind == "gbdt":
            m = HistGradientBoostingClassifier(max_iter=200, learning_rate=0.1, max_leaf_nodes=31,
                                               early_stopping=False, random_state=k)
            m.fit(X[tr], pos[tr].astype(int))
            new[te] = m.decision_function(X[te])
        else:
            sc = StandardScaler().fit(X[tr])
            m = LogisticRegression(max_iter=300, C=1.0)
            m.fit(sc.transform(X[tr]), pos[tr].astype(int))
            new[te] = m.decision_function(sc.transform(X[te]))
    return new


def main():
    pin, tgt, dec, rep = sys.argv[1:5]
    run = sys.argv[5] if len(sys.argv) > 5 else None
    d, feats = read_pin(pin)
    d["decoy"] = d.Label.to_numpy() < 0
    core = d.Peptide.str.replace(r"^[A-Z-]\.|\.[A-Z-]$", "", regex=True)
    charge = np.zeros(len(d), dtype=int)
    for z in range(1, 6):
        if f"charge{z}" in d:
            charge[d[f"charge{z}"].to_numpy() > 0] = z
    d["prec"] = core.str.replace(r"[+-][0-9.]+", "", regex=True) + "/" + core.str.count(r"\+15\.99").astype(str) + "/" + charge.astype(str)
    stripped = core.str.replace(r"[^A-Z]", "", regex=True)
    fold = (pd.util.hash_pandas_object(stripped, index=False).to_numpy() % FOLDS).astype(int)
    perc = pd.concat([pd.read_csv(p, sep="\t", usecols=["PSMId", "score"], dtype={"PSMId": str}) for p in (tgt, dec)])
    s0 = d.SpecId.map(perc.set_index("PSMId").score).to_numpy()
    print(f"{len(d)} rows ({int(d.decoy.sum())} decoys), {len(feats)} features, Percolator score on "
          f"{np.isfinite(s0).sum()} rows")
    s0 = np.where(np.isfinite(s0), s0, np.nanmin(s0) - 1)
    dn = None
    if run:
        x = pq.read_table(rep, columns=["Run", "Q.Value", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge"]).to_pandas()
        x = x[(x["Q.Value"] <= 0.01) & (x.Run == run)]
        dn = set(x["Stripped.Sequence"] + "/" + x["Modified.Sequence"].str.count("UniMod:35").astype(str) + "/" + x["Precursor.Charge"].astype(str))

    def show(name, s):
        parts = []
        for at in (0.01, 0.02, 0.05):
            parts.append(f"q<={at}: {len(count(d, s, at))}")
        line = f"{name:22s} " + "  ".join(parts)
        if dn is not None:
            c = set(count(d, s, 0.01))
            line += f"  | at 1 %: DIA-NN {len(dn)}, both {len(c & dn)}, andes-only {len(c - dn)}"
        print(line, flush=True)

    show("percolator (finalize)", s0)
    for kind in ("logreg", "gbdt"):
        s = s0
        for r in range(ROUNDS):
            s = fit_round(d, feats, s, kind, fold)
            show(f"{kind} round {r + 1}", s)


if __name__ == "__main__":
    main()
