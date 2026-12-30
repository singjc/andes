#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 01:00:00
# Rebuild the keep PR table from the graded JSON files rather than from my own prose.
#
# The paste-ready keep body carries eleven rows of counts. Each number was checked against a recorded
# document earlier, but the documents use several conventions: some tables report a matched count with
# the FDP quoted at 1 % q, some report alpha 0.005 and alpha 0.01 side by side, and one row has no FDP
# written beside it at all. A maintainer reading one table will assume one threshold.
#
# The graders wrote their own output and it is on disk. This reads every eval JSON for the keep arms
# and prints, for each arm and each alpha, the precursor count and the paired entrapment FDP. Then the
# body's table can carry a threshold and an FDP for every row, taken from the grader and not from me.
#
# Older JSONs key an arm as `arm` and newer ones as `label`, so both are read.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/keeptable; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/table.md 2>&1
import glob, json, os

E = "/nfs/research/juan/singj/pr654/r96/eval"
print("# The keep arms as the grader recorded them\n")
print("Every row below comes from an eval JSON, not from prose. `pkeep` arms carry the flag and")
print("`retr`, `main` or `kod2` arms are their baselines.\n")

def arms(obj):
    """Yield (label, payload) from either key convention, at any nesting the graders used."""
    if isinstance(obj, dict):
        lab = obj.get("label") or obj.get("arm")
        if lab:
            yield str(lab), obj
        for v in obj.values():
            yield from arms(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from arms(v)

def grab(p):
    """Pull every (alpha, count, fdp) triple a payload carries.

    The graders write `precursor_paired` as a list of {alpha, N, paired, paired_se}. An earlier
    version of this script guessed the container and field names and found nothing at all, which is
    why the key is now read from the file and not from memory.
    """
    out = []
    for key in ("precursor_paired", "precursor_global_q", "precursor_native", "precursor"):
        g = p.get(key)
        if isinstance(g, list):
            for row in g:
                if isinstance(row, dict) and row.get("alpha") is not None:
                    n = row.get("N", row.get("n"))
                    f = row.get("paired", row.get("lower"))
                    if n is not None:
                        out.append((key, row["alpha"], n, f))
    return out

for path in sorted(glob.glob(os.path.join(E, "*.json"))):
    try:
        obj = json.load(open(path))
    except Exception as exc:
        print(f"- `{os.path.basename(path)}` unreadable: {exc}")
        continue
    rows = []
    for lab, payload in arms(obj):
        if not any(k in lab.lower() for k in ("keep", "retr", "main", "kod2", "andes")):
            continue
        for key, a, n, f in grab(payload):
            if a in (0.005, 0.01):
                rows.append((lab, key, a, n, f))
    if not rows:
        continue
    print(f"\n## `{os.path.basename(path)}`\n")
    print("| arm | measure | alpha | precursors | paired FDP |")
    print("|---|---|---|---|---|")
    seen = set()
    for lab, key, a, n, f in rows:
        k = (lab, key, str(a))
        if k in seen:
            continue
        seen.add(k)
        fs = f"{f:.5f}" if isinstance(f, float) else ("not recorded" if f is None else str(f))
        print(f"| `{lab}` | {key} | {a} | {n:,} | {fs} |")
EOF
echo done
