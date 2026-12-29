#!/bin/bash
#SBATCH -p standard
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 02:00:00
# Is the per-run PIN the set of rows andes writes, or is the study PIN? dp_overlap2 and dp_overlap3
# both build their "written" set from the per-run `*.pin` files and skip `study.*.pin`, then take
# "accepted" from the rescored tables. rejdepth, reading only the rescored tables, says just 2,282 of
# DIA-NN's sequences never reach any q in retr-ms4-k300, where dp_overlap3 says 16,059 never get a
# row at all. Both cannot be right, and the two arms and the key are identical, so the difference is
# the definition of "written".
#
# The suspicion: cross-run transfer runs after the per-run search, so the study PIN carries rows for
# peptides seen in other runs that the per-run PIN never had. If so, the never-written column of both
# earlier scripts is overstated, and the nomination hole is smaller than this work has been saying.
#
# This checks it directly: sequences that reach q <= 0.01 in one run's rescored table, looked for in
# that same run's per-run PIN and in its study PIN.
set -uo pipefail
O=/nfs/research/juan/singj/pr654/r96/eval/pinsource; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import glob, os

D = "/nfs/research/juan/singj/pr654/r96/retr-ms4-k300/CI-diapasef"

def strip_mods(seq):
    s = str(seq)
    if len(s) > 4 and s[1] == '.' and s[-2] == '.':
        s = s[2:-2]
    out = []; depth = 0
    for ch in s:
        if ch in '([':
            depth += 1
        elif ch in ')]':
            depth -= 1
        elif depth == 0 and ch.isalpha():
            out.append(ch)
    return ''.join(out)

psms = sorted(glob.glob(os.path.join(D, "study.*.percolator.target.psms.txt")))
print("# Which PIN is the set of rows andes writes?\n")
if not psms:
    print("no rescored tables")
    raise SystemExit

# One run, so the comparison stays inside one run's own files.
p = psms[0]
run = os.path.basename(p)[len("study."):-len(".percolator.target.psms.txt")]
print(f"Run `{run}`, arm `retr-ms4-k300`.\n")

accepted = set()
with open(p) as f:
    h = f.readline().rstrip("\n").split("\t")
    i_q, i_pep = h.index("q-value"), h.index("peptide")
    for line in f:
        c = line.rstrip("\n").split("\t")
        if len(c) <= max(i_q, i_pep):
            continue
        try:
            if float(c[i_q]) <= 0.01:
                accepted.add(strip_mods(c[i_pep]))
        except ValueError:
            pass
print(f"Sequences accepted at q <= 0.01 in this run: {len(accepted):,}\n")

def seqs_of(path):
    out = set()
    if not os.path.exists(path):
        return None
    with open(path) as f:
        h = f.readline().rstrip("\n").split("\t")
        try:
            i_lab, i_pep = h.index("Label"), h.index("Peptide")
        except ValueError:
            return None
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= max(i_lab, i_pep) or c[i_lab] != "1":
                continue
            out.add(strip_mods(c[i_pep]))
    return out

per_run = seqs_of(os.path.join(D, f"{run}.pin"))
study = seqs_of(os.path.join(D, f"study.{run}.pin"))

print("| file | distinct target sequences | accepted sequences it is missing |")
print("|---|---|---|")
for name, s in (("per-run `<run>.pin`", per_run), ("merged `study.<run>.pin`", study)):
    if s is None:
        print(f"| {name} | not readable | |")
        continue
    miss = len(accepted - s)
    print(f"| {name} | {len(s):,} | {miss:,} ({100.0 * miss / max(len(accepted), 1):.1f} %) |")
print()
if per_run is not None and study is not None:
    only_study = len(study - per_run)
    print(f"Sequences in the study PIN that the per-run PIN never had: **{only_study:,}**.\n")
    print("A large number here means the merged PIN carries rows the per-run search did not write,")
    print("which is what cross-run transfer does, and it means the never-written column of")
    print("dp_overlap2 and dp_overlap3 counts transferred identifications as nomination failures.")
EOF
echo "report written"
