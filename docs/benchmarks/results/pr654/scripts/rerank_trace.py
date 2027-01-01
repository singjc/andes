"""Where the pass-1 per-scan re-rank drops traced precursors (D6 15 ng, pre-re-rank PIN).

usage: rerank_trace.py TRACE_TSV PRE_PIN POST_PIN

PRE_PIN is a hard link to the PIN taken when the re-rank started (all pool rows, prediction
columns in), POST_PIN the PIN after it. The re-rank keeps the best --top-n rows per scan by
z(RawScore) + z(andesms2_spectral_angle) + an RT term (andes/src/bin/andes/dia.rs rerank_pin);
the z-scores are over all rows. This script recomputes the first two terms (the RT term is left
out) and, per traced precursor, its best rank within a scan by that sum, by RawScore alone and by
the spectral angle alone. Rows of one scan are contiguous in the PIN (checked and reported).
"""
import re
import sys
from collections import defaultdict

trace, pre, post = sys.argv[1], sys.argv[2], sys.argv[3]
TOP = 10
label, length = {}, {}
for line in open(trace):
    f = line.rstrip("\n").split("\t")
    label[(f[0], int(f[1]))] = f[5]
    length[(f[0], int(f[1]))] = len(f[0])
seqs = {k[0] for k in label}


def bare(p):
    if p.count(".") >= 2:
        p = p[p.index(".") + 1:p.rindex(".")]
    return re.sub(r"\[[^\]]*\]|\([^)]*\)|[^A-Z]", "", p)


def header(path):
    with open(path) as fh:
        return fh.readline().rstrip("\n").split("\t")


h = header(pre)
col = {c: i for i, c in enumerate(h)}
c_scan, c_raw, c_sa, c_pep = col["ScanNr"], col["RawScore"], col["andesms2_spectral_angle"], col["Peptide"]
charge_cols = [(int(c[6:]), i) for c, i in col.items() if c.lower().startswith("charge") and c[6:].isdigit()]
print(f"columns: {len(h)}, charge columns {sorted(z for z, _ in charge_cols)}")


def charge_of(x):
    for z, i in charge_cols:
        if x[i] == "1":
            return z
    return 0


def key_of(x):
    sid = x[0]
    p = sid.rsplit("_", 3)
    return (p[0] if len(p) == 4 and p[2] == x[c_scan] else sid.rsplit("_", 2)[0]) + "\t" + x[c_scan]


# pass 1: global mean and sd of RawScore and the spectral angle
n = sr = srr = ss = sss = 0.0
with open(pre) as fh:
    fh.readline()
    for line in fh:
        x = line.split("\t", c_sa + 1 if c_sa > c_raw else c_raw + 1)
        try:
            r, s = float(x[c_raw]), float(x[c_sa])
        except ValueError:
            continue
        n += 1
        sr += r
        srr += r * r
        ss += s
        sss += s * s
mr, ms = sr / n, ss / n
dr, ds = max((srr / n - mr * mr) ** 0.5, 1e-12), max((sss / n - ms * ms) ** 0.5, 1e-12)
print(f"rows {int(n)}, RawScore {mr:.3f} +- {dr:.3f}, spectral angle {ms:.3f} +- {ds:.3f}")

# post PIN: which traced precursors survived the re-rank
survived = set()
hp = header(post)
cp = {c: i for i, c in enumerate(hp)}
with open(post) as fh:
    fh.readline()
    for line in fh:
        x = line.rstrip("\n").split("\t")
        b = bare(x[cp["Peptide"]])
        if b in seqs:
            z = 0
            for zz, i in charge_cols:
                if h[i] in cp and x[cp[h[i]]] == "1":
                    z = zz
            survived.add((b, z))

# pass 2: stream scans, rank traced rows within their scan
best = defaultdict(lambda: [10 ** 9, 10 ** 9, 10 ** 9, 0])  # combined, raw, sa rank; scans
done, broken = set(), 0


def flush(k, rows):
    global broken
    if not rows:
        return
    if k in done:
        broken += 1
    done.add(k)
    hits = [i for i, r in enumerate(rows) if r[3] in label]
    if not hits:
        return
    comb = sorted(range(len(rows)), key=lambda i: -(rows[i][0] + rows[i][1]))
    byr = sorted(range(len(rows)), key=lambda i: -rows[i][0])
    bys = sorted(range(len(rows)), key=lambda i: -rows[i][1])
    rc = {i: j for j, i in enumerate(comb)}
    rr = {i: j for j, i in enumerate(byr)}
    rs = {i: j for j, i in enumerate(bys)}
    for i in hits:
        b = best[rows[i][3]]
        b[0] = min(b[0], rc[i] + 1)
        b[1] = min(b[1], rr[i] + 1)
        b[2] = min(b[2], rs[i] + 1)
        b[3] += 1


cur, rows = None, []
with open(pre) as fh:
    fh.readline()
    for line in fh:
        x = line.rstrip("\n").split("\t")
        k = key_of(x)
        if k != cur:
            flush(cur, rows)
            cur, rows = k, []
        try:
            r, s = (float(x[c_raw]) - mr) / dr, (float(x[c_sa]) - ms) / ds
        except ValueError:
            continue
        rows.append((r, s, 0, (bare(x[c_pep]), charge_of(x))))
flush(cur, rows)
print(f"scans {len(done)}, scans seen in more than one block {broken}")


def med(v):
    v = sorted(v)
    return v[len(v) // 2] if v else float("nan")


for lab in ["absent", "both"]:
    ks = [k for k in label if label[k] == lab]
    inpool = [k for k in ks if k in best]
    print(f"== {lab}: n {len(ks)}, in the pool {len(inpool)} ({len(inpool) / max(len(ks), 1):.1%}), "
          f"survived the re-rank {sum(k in survived for k in ks)}")
    print("   len    pool  best-rank<=10(raw+sa)  median best rank: raw+sa  raw  angle")
    for lo, hi in [(7, 8), (9, 10), (11, 12), (13, 15), (16, 30), (7, 30)]:
        kk = [k for k in inpool if lo <= length[k] <= hi]
        m = max(len(kk), 1)
        print(f"   {lo:2d}-{hi:<2d} {len(kk):6d}   {sum(best[k][0] <= TOP for k in kk) / m:6.1%}"
              f"                 {med([best[k][0] for k in kk])}   {med([best[k][1] for k in kk])}"
              f"   {med([best[k][2] for k in kk])}")
