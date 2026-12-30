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
# and prints, for each arm and each alpha, the precursor count for each run and the paired entrapment
# FDP. Then the body's table can carry a threshold and an FDP for every row, taken from the grader and
# not from me.
#
# Two earlier versions of this script found nothing, because I guessed where the numbers sit in the
# file twice. They sit at `arm['runs'][<run>]['precursor_paired']`, a list of five alphas with `N` and
# `paired` in each. That was found by printing the structure, which is what I should have done first.
#
# A third pass widened the search. Reading one eval directory matched only 5 of the 22 figures in the
# keep PR body, which says nothing about the other 17: the arms were graded into several directories
# under two roots. This version walks every `eval` directory under both roots.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/keeptable; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/table.md 2>&1
import glob, json, os

ROOTS = ["/nfs/research/juan/singj/pr654",
         "/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96"]
print("# The keep arms as the grader recorded them\n")
print("Every row below comes from an eval JSON, not from prose. `pkeep` arms carry the flag and")
print("`retr`, `main` or `kod2` arms are their baselines.\n")

def arms(obj):
    """Yield (name, payload) for every arm entry.

    Three conventions are in use. Newer files carry `label`. Older files leave `label` as null and
    carry `arm` set to the data set name, which is useless for telling two arms apart, so `tool` is
    the field that identifies them there. All three are tried in that order.
    """
    if isinstance(obj, dict):
        name = obj.get("label") or obj.get("tool") or obj.get("arm")
        if name and ("runs" in obj or "quant" in obj):
            yield str(name), obj
        for v in obj.values():
            yield from arms(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from arms(v)

def grab(p):
    """Mean precursor count and mean paired FDP for each alpha, over the arm's runs.

    The path had to be discovered by inspection after two wrong guesses. It is
    `arm['runs'][<run name>]['precursor_paired']`, a list of five alphas, each with `N` and `paired`.
    The counts are therefore per run, which is also how the PR body quotes them.
    """
    runs = p.get("runs")
    if not isinstance(runs, dict):
        return []
    acc = {}
    for run, payload in runs.items():
        if not isinstance(payload, dict):
            continue
        for row in payload.get("precursor_paired") or []:
            if not isinstance(row, dict):
                continue
            a = row.get("alpha")
            n = row.get("N")
            f = row.get("paired")
            if a is None or n is None:
                continue
            s = acc.setdefault(a, [0, 0.0, 0])
            s[0] += n
            s[1] += f if isinstance(f, (int, float)) else 0.0
            s[2] += 1
    out = []
    for a, (tot, fsum, k) in sorted(acc.items()):
        if k:
            out.append((a, tot / k, fsum / k, k))
    return out

paths = []
for root in ROOTS:
    paths += glob.glob(os.path.join(root, "**", "eval", "**", "*.json"), recursive=True)
    paths += glob.glob(os.path.join(root, "eval", "*.json"))
print(f"Reading {len(set(paths))} eval JSON files under {len(ROOTS)} roots.\n")
for path in sorted(set(paths)):
    try:
        obj = json.load(open(path))
    except Exception as exc:
        print(f"- `{os.path.basename(path)}` unreadable: {exc}")
        continue
    rows = []
    for lab, payload in arms(obj):
        for a, n, f, k in grab(payload):
            if a in (0.005, 0.01):
                rows.append((lab, a, n, f, k))
    if not rows:
        continue
    print(f"\n## `{os.path.basename(path)}`\n")
    print("| arm | alpha | precursors for each run | paired FDP | runs |")
    print("|---|---|---|---|---|")
    seen = set()
    for lab, a, n, f, k in rows:
        key = (lab, str(a))
        if key in seen:
            continue
        seen.add(key)
        print(f"| `{lab}` | {a} | {n:,.0f} | {f:.5f} | {k} |")
EOF
echo done
