#!/bin/bash
#SBATCH -J peplen
#SBATCH -t 0:40:00
#SBATCH --mem=32G
#SBATCH -c 4
#SBATCH -o /nfs/research/juan/singj/pr654/r96/eval/peplen/slurm-%j.out
# peplen.sbatch DS BASE ARM [ARM...]: peptide length of what each arm gains over BASE, and how much
# of each gain the other arms also find.
#
# vnlen.sbatch answered this for the fair vote against the retrieval depth and found that both act on
# the length bias, gaining peptides of median length 12 against a baseline median of 15, with 67.5 %
# of the fair vote's gain also found by depth 300. The same question applies to every change proposed
# under PR 654: if the peptide keep recovers the same short peptides, then stacking the changes gives
# much less than the sum of their separate gains, and the combined proposal has to say so.
#
# Reads each arm's q<=0.01 TSV, which holds one row a precursor with its peptide, so no search runs.
set -u
DS=$1; shift
BASE=$1; shift
O=/nfs/research/juan/singj/pr654/r96/eval/peplen
mkdir -p $O
unset PYTHONPATH
export OPENBLAS_NUM_THREADS=1
/hps/software/users/juan/pride/anaconda3/bin/python3 - "$DS" "$BASE" "$@" <<'PY' > $O/$DS-$BASE.md 2>&1
import glob
import statistics as st
import sys

R = "/nfs/research/juan/singj/pr654/r96"
W = (
    "/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/"
    "2026-12-10_04_test_pr654-multibench/r96"
)
ds, base, arms = sys.argv[1], sys.argv[2], sys.argv[3:]


def read(arm):
    """Peptide -> length for the arm's q<=0.01 identifications, over every run of the set."""
    out = {}
    files = glob.glob(f"{R}/{arm}/{ds}/*.q0p01.tsv") or glob.glob(f"{W}/{arm}/{ds}/*.q0p01.tsv")
    for f in files:
        with open(f) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            if "peptide" not in head:
                continue
            ip = head.index("peptide")
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) <= ip:
                    continue
                seq = "".join(c for c in p[ip] if c.isalpha())
                if 5 <= len(seq) <= 60:
                    out[p[ip]] = len(seq)
    return out, len(files)


print(f"# Peptide length of what each arm gains over `{base}` on {ds}\n")
sets = {}
for a in [base] + arms:
    s, n = read(a)
    sets[a] = s
    print(f"- `{a}`: {len(s)} peptides at q<=0.01 over {n} run files")

if not sets[base]:
    print(f"\nNo identifications read for the baseline `{base}`.")
    raise SystemExit

b = sets[base]
bm = st.median(list(b.values()))
print(f"\nBaseline median peptide length {bm:.1f}.\n")
print("| arm | peptides | median length | gained over base | median length of the gain |")
print("|---|---|---|---|---|")
for a in [base] + arms:
    v = list(sets[a].values())
    if not v:
        continue
    gain = [n for p, n in sets[a].items() if p not in b]
    g = f"{st.median(gain):.1f}" if gain else "-"
    print(f"| `{a}` | {len(v)} | {st.median(v):.1f} | {len(gain)} | {g} |")

if len(arms) >= 2:
    print("\n## How much of each gain the other arms also find\n")
    print("| gain of | peptides | also in | shared | share |")
    print("|---|---|---|---|---|")
    for a in arms:
        ga = set(sets[a]) - set(b)
        for other in arms:
            if other == a or not sets[other]:
                continue
            go = set(sets[other]) - set(b)
            sh = len(ga & go)
            pct = 100.0 * sh / max(1, len(ga))
            print(f"| `{a}` | {len(ga)} | `{other}` | {sh} | {pct:.1f} % |")

print("\nA gain whose median length is below the baseline median is a gain against the vote's bias")
print("towards long peptides. A high shared share between two arms means they reach the same")
print("peptides, so stacking them gives less than the sum of their separate gains.")
PY
echo "done: $O/$DS-$BASE.md"
