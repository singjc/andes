#!/bin/bash
#SBATCH -J vnlen
#SBATCH -t 0:40:00
#SBATCH --mem=32G
#SBATCH -c 4
#SBATCH -o /nfs/research/juan/singj/pr654/r96/eval/vnlen/slurm-%j.out
# Do the depth flag and the fair vote gain the same peptides?
#
# The two were measured to overlap rather than add: on D8a the fair vote is worth +3.7 % at the
# default depth and +1.1 % on top of depth 300. The explanation offered was that a deeper pool
# already reaches the short peptides the raw-count ranking pushed below the cut. That was an
# assertion, so this checks it from the four arms' own output rather than leaving it as a story.
#
# Reads each arm's q<=0.01 identifications and reports the peptide length distribution, then the
# length of what each arm gains over the shared baseline. If the explanation holds, both the depth
# flag's gains and the fair vote's gains are shorter than the baseline's median, and the peptides the
# fair vote adds at the default depth are largely already in the depth-300 arm.
set -u
O=/nfs/research/juan/singj/pr654/r96/eval/vnlen
mkdir -p $O
unset PYTHONPATH
export OPENBLAS_NUM_THREADS=1
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'PY' > $O/report.md 2>&1
import glob
import statistics as st

R = "/nfs/research/juan/singj/pr654/r96"
ARMS = [
    ("raw, default depth", "vnorm-ms8-v0"),
    ("share, default depth", "vnorm-ms8-v1"),
    ("raw, depth 300", "vnorm-ms8-v0-k300"),
    ("share, depth 300", "vnorm-ms8-v1-k300"),
]


def read(arm):
    """Peptide sequence -> length, for the arm's q<=0.01 target identifications."""
    out = {}
    for f in glob.glob(f"{R}/{arm}/D8a/*.q0p01.tsv"):
        with open(f) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            try:
                ip = head.index("peptide")
            except ValueError:
                cands = [i for i, h in enumerate(head) if "peptide" in h.lower()]
                if not cands:
                    return {}, head
                ip = cands[0]
            idec = None
            for i, h in enumerate(head):
                if h.lower() in ("is_decoy", "decoy", "label"):
                    idec = i
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if idec is not None and p[idec].strip().lower() in ("true", "1", "-1"):
                    continue
                seq = "".join(c for c in p[ip] if c.isalpha())
                if 5 <= len(seq) <= 60:
                    out[p[ip]] = len(seq)
    return out, head


sets = {}
head = []
for label, arm in ARMS:
    s, head = read(arm)
    sets[label] = s
    print(f"- `{arm}`: {len(s)} peptides at q<=0.01")

if not any(sets.values()):
    print("\nNo peptide column found. Header was:\n")
    print(", ".join(f"`{h}`" for h in head))
    raise SystemExit

print("\n## Peptide length of each arm's identifications\n")
print("| arm | peptides | median length | mean |")
print("|---|---|---|---|")
for label, _ in ARMS:
    v = list(sets[label].values())
    if v:
        print(f"| {label} | {len(v)} | {st.median(v):.1f} | {st.mean(v):.2f} |")

base = sets["raw, default depth"]
print("\n## Length of what each change gains over the raw count at the default depth\n")
print("| change | gained | median length of the gain | baseline median |")
print("|---|---|---|---|")
for label in ("share, default depth", "raw, depth 300", "share, depth 300"):
    gain = [n for p, n in sets[label].items() if p not in base]
    if gain:
        print(
            f"| {label} | {len(gain)} | {st.median(gain):.1f} | "
            f"{st.median(list(base.values())):.1f} |"
        )

share_gain = set(sets["share, default depth"]) - set(base)
depth_gain = set(sets["raw, depth 300"]) - set(base)
both = share_gain & depth_gain
print("\n## Do the two changes gain the same peptides?\n")
print(f"- the fair vote gains {len(share_gain)} peptides the baseline misses")
print(f"- depth 300 gains {len(depth_gain)}")
print(f"- **{len(both)} are gained by both**, which is "
      f"{100.0 * len(both) / max(1, len(share_gain)):.1f} % of the fair vote's gain")
print("\nA high share means the two changes reach the same peptides, which is what an overlap means")
print("and why the fair vote adds less once the depth is already raised. A low share would refute")
print("that explanation and mean the two find different things while still not adding up.")
PY
echo done
