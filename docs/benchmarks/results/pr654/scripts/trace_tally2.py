"""Tally the v2 ANDES_DIA_TRACE lines (votes, key, cut) for the vote-cut loss.

usage: trace_tally2.py TRACE_TSV SEARCH_LOG

For every traced precursor, over the spectra where the MS1 gate accepted it:
  best votes, best (key - cut) margin; kept if selected anywhere.
Never-kept precursors split into
  floor   fewer than 3 matched fragments in every gated spectrum
  rank    3 or more matches somewhere, below the worst kept form's key everywhere
Printed for the `absent` and `both` labels, by length.
"""
import math
import sys
from collections import defaultdict

trace, log = sys.argv[1], sys.argv[2]
label, length = {}, {}
for line in open(trace):
    f = line.rstrip("\n").split("\t")
    k = (f[0], int(f[1]))
    label[k] = f[5]
    length[k] = len(f[0])

# per precursor: gated spectra, kept anywhere, best votes, best margin, votes in kept spectra
st = defaultdict(lambda: {"g": 0, "kept": False, "v": -1, "m": -math.inf, "kv": []})
for line in open(log, errors="replace"):
    if "dia_trace\t" not in line:
        continue
    f = line[line.index("dia_trace\t"):].rstrip("\n").split("\t")
    if len(f) < 13 or f[6] != "gate=true":
        continue
    kv = {x.split("=")[0]: x.split("=")[1] for x in f[6:]}
    s = st[(f[4], int(f[5]))]
    s["g"] += 1
    if kv["selected"] == "true":
        s["kept"] = True
    if kv["votes"] != "lt_floor":
        v = int(kv["votes"])
        s["v"] = max(s["v"], v)
        m = float(kv["key"]) - float(kv["cut"])
        s["m"] = max(s["m"], m)
        if kv["selected"] == "true":
            s["kv"].append(v)


def med(x):
    x = sorted(x)
    return x[len(x) // 2] if x else float("nan")


for lab in ["absent", "both"]:
    ks = [k for k in label if label[k] == lab and st[k]["g"] > 0]
    print(f"== {lab}: {len(ks)} gated at least once")
    print("   len    n   kept  floor  rank   median best votes (never kept / kept)  "
          "median margin to cut (rank)")
    for lo, hi in [(7, 8), (9, 10), (11, 12), (13, 15), (16, 30), (7, 30)]:
        kk = [k for k in ks if lo <= length[k] <= hi]
        kept = [k for k in kk if st[k]["kept"]]
        floor = [k for k in kk if not st[k]["kept"] and st[k]["v"] < 0]
        rank = [k for k in kk if not st[k]["kept"] and st[k]["v"] >= 0]
        n = max(len(kk), 1)
        print(f"   {lo:2d}-{hi:<2d} {len(kk):5d} {len(kept) / n:6.1%} {len(floor) / n:6.1%} "
              f"{len(rank) / n:6.1%}   {med([st[k]['v'] for k in rank])} / "
              f"{med([max(st[k]['kv']) for k in kept if st[k]['kv']])}"
              f"   {med([st[k]['m'] for k in rank]):.2f}")
