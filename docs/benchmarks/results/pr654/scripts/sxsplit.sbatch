#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=128G
#SBATCH -t 06:00:00
# Where does the SCIEX gap live? andes reaches 38,316 precursors for each run on PXD002952 at alpha
# 0.005 against DIA-NN's 81,218 and OpenDIA's 64,781, all at a matched paired entrapment FDP. That is
# 47 % of DIA-NN on a vendor nobody has looked at in this series, and no flag measured so far was
# shaped on it.
#
# This is the rejsplit decomposition applied to that set. For every sequence DIA-NN accepts at 1 % q,
# it asks which of four states andes is in: accepted at 1 % q, scored and near the cut (q <= 0.1),
# scored and far from it (q > 0.1), or never scored at all. The split is read from the rescored tables
# alone, where the columns sum by construction and no choice of PIN can bias them, which is the fault
# that invalidated the first nomination figures on diaPASEF.
#
# The merged study tables are read, not the per-run ones. pinsource showed a per-run file misses 18.2 %
# of what a run accepts on CI-diapasef, because cross-run transfer runs after the per-run search.
#
# Prediction, written before the numbers. On CI-diapasef after eight slices the shape was 64.5 %
# accepted, 4.9 % never scored, about 5 % near the cut and about 25 % far from it. SCIEX TripleTOF has
# wide isolation windows and no ion mobility to separate co-eluting precursors, so I expect the
# never-scored share to be clearly larger here than 4.9 %, and the accepted share near 45 to 50 %. If
# instead the never-scored share is small and the far share is very large, then andes finds these
# precursors and ranks them badly, which would point at the rescorer rather than at retrieval, and
# would make the depth flag the wrong tool for this vendor.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/sxsplit; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import glob, os
import pandas as pd

R = "/nfs/research/juan/singj/pr654/r96"
DS = "PXD002952"
ARM = "andes"
D = f"{R}/{ARM}/{DS}"
DN = f"{R}/diann/{DS}/report.parquet"
if not os.path.exists(DN):
    DN = f"{R}/diann/{DS}/report-first-pass.parquet"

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

print("# PXD002952 (SCIEX TripleTOF 6600): where the gap lives\n")
print(f"Arm `{ARM}`, default depth, one slice. DIA-NN report: `{os.path.basename(DN)}`.\n")

dn = pd.read_parquet(DN)
cols = {c.lower(): c for c in dn.columns}
qc = cols.get('q.value', cols.get('q_value', cols.get('qvalue')))
pc = cols.get('modified.sequence', cols.get('modified_sequence'))
rc = cols.get('run', cols.get('file.name', cols.get('filename')))
acc = dn[dn[qc] <= 0.01]
print(f"DIA-NN accepts {len(acc):,} precursor rows over all runs.\n")

# Per run, so the comparison is within one run and not across the study.
rows = []
for p in sorted(glob.glob(os.path.join(D, "study.*.percolator.target.psms.txt"))):
    run = os.path.basename(p)[len("study."):-len(".percolator.target.psms.txt")]
    best = {}
    with open(p) as f:
        h = f.readline().rstrip("\n").split("\t")
        i_q, i_pep = h.index("q-value"), h.index("peptide")
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) <= max(i_q, i_pep):
                continue
            try:
                q = float(c[i_q])
            except ValueError:
                continue
            k = strip_mods(c[i_pep])
            if k not in best or q < best[k]:
                best[k] = q
    if rc is not None:
        sub = acc[acc[rc].astype(str).str.contains(run.split('.')[0], regex=False, na=False)]
        if sub.empty:
            sub = acc
    else:
        sub = acc
    want = {strip_mods(x) for x in sub[pc]}
    if not want:
        continue
    a = sum(1 for k in want if best.get(k, 9.9) <= 0.01)
    near = sum(1 for k in want if 0.01 < best.get(k, 9.9) <= 0.1)
    far = sum(1 for k in want if 0.1 < best.get(k, 9.9) <= 1.1)
    none = sum(1 for k in want if k not in best)
    rows.append((run[-3:], len(want), a, near, far, none))

if not rows:
    print("no runs matched")
    raise SystemExit

print("## Every DIA-NN sequence, by what andes did with it\n")
print("| run | DIA-NN sequences | accepted | near the cut | far from it | never scored |")
print("|---|---|---|---|---|---|")
T = [0, 0, 0, 0, 0]
for r, n, a, ne, fa, no in rows:
    print(f"| {r} | {n:,} | {a/n*100:.1f} % | {ne/n*100:.1f} % | {fa/n*100:.1f} % | {no/n*100:.1f} % |")
    T[0] += n; T[1] += a; T[2] += ne; T[3] += fa; T[4] += no
n = T[0]
print(f"| **all** | **{n:,}** | **{T[1]/n*100:.1f} %** | **{T[2]/n*100:.1f} %** "
      f"| **{T[3]/n*100:.1f} %** | **{T[4]/n*100:.1f} %** |")
print()
print("The four states are exclusive and sum to 100 % by construction, so no choice of input file can")
print("move work between the columns.\n")
print("Compare with CI-diapasef after eight slices: 64.5 % accepted, 4.9 % never scored, about 5 % near")
print("the cut and about 25 % far from it. A larger never-scored share here means retrieval misses the")
print("precursor, which a deeper pool can reach. A larger far share means andes finds it and ranks it")
print("badly, which a deeper pool cannot fix.\n")
EOF
echo "report written"
