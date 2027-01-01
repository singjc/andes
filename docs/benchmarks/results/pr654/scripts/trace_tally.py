"""Tally the ANDES_DIA_TRACE lines of one run against the trace file's labels.

usage: trace_tally.py TRACE_TSV SEARCH_LOG

Per traced precursor (sequence, charge), over every slice spectrum the trace reported it in:
  untraced      no spectrum inside its DIA-NN elution bounds had its mass in the window
  gate_never    traced, but the MS1 gate never accepted its mass
  never_kept    the gate accepted it at least once, the fragment-index selection never kept it,
                split into under_floor (no gated spectrum had a full list) and cut_possible
  kept          the selection kept it at least once (so any loss is after selection)
Printed for the `absent` and `both` labels, overall and by length.
"""
import sys
from collections import Counter, defaultdict

trace, log = sys.argv[1], sys.argv[2]
label, length = {}, {}
for line in open(trace):
    f = line.rstrip("\n").split("\t")
    k = (f[0], int(f[1]))
    label[k] = f[5]
    length[k] = len(f[0])

FULL = 100  # FRAGMENT_INDEX_TOP_K: a list this long may have cut the precursor
seen = defaultdict(lambda: [0, 0, 0, 0])  # spectra, gate passes, kept, gated with a full list
for line in open(log, errors="replace"):
    if "dia_trace\t" not in line:
        continue
    f = line[line.index("dia_trace\t"):].rstrip("\n").split("\t")
    k = (f[4], int(f[5]))
    s = seen[k]
    s[0] += 1
    s[1] += f[6] == "gate=true"
    s[2] += f[7] == "selected=true"
    s[3] += f[6] == "gate=true" and int(f[8].split("=")[1]) >= FULL


def stage(k):
    s = seen.get(k)
    if not s:
        return "untraced"
    if s[1] == 0:
        return "gate_never"
    if s[2] == 0:
        # under_floor: every gated spectrum had room in its list, so the precursor missed the
        # 3-match floor; cut_possible: at least one gated spectrum had a full top-100 list
        return "cut_possible" if s[3] else "under_floor"
    return "kept"


stages = ["untraced", "gate_never", "under_floor", "cut_possible", "kept"]
for lab in ["absent", "both"]:
    ks = [k for k in label if label[k] == lab]
    c = Counter(stage(k) for k in ks)
    n = len(ks)
    print(f"{lab:7s} n={n} " + " ".join(f"{s}={c[s]} ({c[s] / max(n, 1):.1%})" for s in stages))
    for lo, hi in [(7, 8), (9, 10), (11, 12), (13, 15), (16, 30)]:
        kk = [k for k in ks if lo <= length[k] <= hi]
        cc = Counter(stage(k) for k in kk)
        m = len(kk)
        print(f"   len {lo}-{hi} n={m} " + " ".join(f"{s}={cc[s] / max(m, 1):.1%}" for s in stages))
    spectra = [seen[k][0] for k in ks if k in seen]
    gates = [seen[k][1] / seen[k][0] for k in ks if k in seen and seen[k][0]]
    if spectra:
        spectra.sort()
        gates.sort()
        print(f"   spectra per traced precursor median {spectra[len(spectra) // 2]}, "
              f"gate pass share median {gates[len(gates) // 2]:.2f}")
