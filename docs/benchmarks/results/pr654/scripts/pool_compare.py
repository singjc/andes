"""Compare the pass-1 pools (PIN rows before the per-scan re-rank) of two runs of one raw file.

usage: pool_compare.py TRACE_TSV NAME=PRE_PIN [NAME=PRE_PIN ...]

Per pool: rows, scans, rows per scan, the decoy share of rows, rows and decoy share by peptide
length, and how many of the traced precursors (DIA-NN only = absent, found by both = both) have
a row in the pool. A vote cut that floods the pool with short forms shows as a shift of rows to
short lengths with a higher decoy share there.
"""
import re
import sys
from collections import Counter

trace = sys.argv[1]
label = {}
for line in open(trace):
    f = line.rstrip("\n").split("\t")
    label[(f[0], int(f[1]))] = f[5]
seqs = {k[0] for k in label}
BINS = [(7, 8), (9, 10), (11, 12), (13, 15), (16, 20), (21, 30)]


def bare(p):
    if p.count(".") >= 2:
        p = p[p.index(".") + 1:p.rindex(".")]
    return re.sub(r"\[[^\]]*\]|\([^)]*\)|[^A-Z]", "", p)


for arg in sys.argv[2:]:
    name, path = arg.split("=", 1)
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        col = {c: i for i, c in enumerate(h)}
        cl, cs, cp = col["Label"], col["ScanNr"], col["Peptide"]
        charge = [(int(c[6:]), i) for c, i in col.items() if c.lower().startswith("charge") and c[6:].isdigit()]
        rows, dec, scans = 0, 0, set()
        by_len, dec_len = Counter(), Counter()
        present = set()
        for line in fh:
            x = line.rstrip("\n").split("\t")
            rows += 1
            d = x[cl] == "-1"
            dec += d
            scans.add(x[0].rsplit("_", 2)[0] + "\t" + x[cs])
            b = bare(x[cp])
            n = len(b)
            lb = next((f"{lo}-{hi}" for lo, hi in BINS if lo <= n <= hi), "other")
            by_len[lb] += 1
            dec_len[lb] += d
            if not d and b in seqs:
                z = next((zz for zz, i in charge if x[i] == "1"), 0)
                present.add((b, z))
    print(f"== {name}: rows {rows}, scans {len(scans)}, rows/scan {rows / max(len(scans), 1):.1f}, "
          f"decoy share {dec / max(rows, 1):.3f}")
    print("   length  row share  decoy share")
    for lo, hi in BINS:
        k = f"{lo}-{hi}"
        print(f"   {k:6s}  {by_len[k] / max(rows, 1):8.3f}  {dec_len[k] / max(by_len[k], 1):10.3f}")
    for lab in ["absent", "both"]:
        ks = [k for k in label if label[k] == lab]
        print(f"   traced {lab}: {sum(k in present for k in ks)} of {len(ks)} have a target row in the pool")
