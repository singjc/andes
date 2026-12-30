#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=128G
#SBATCH -t 06:00:00
# Did the flags close the hole they were predicted to close on SCIEX?
#
# `sxsplit.sbatch` decomposed the SCIEX gap on the baseline arm and found 44.0 % accepted, 6.0 % near
# the cut, 24.3 % far from it and **25.7 % never scored**, the last being 5.2 times the CI-diapasef
# figure. The prediction written from that was specific: the retrieval-depth flag acts on the
# never-scored column, so it should pay most on this vendor. It did, +13.2 % at the count level.
#
# This checks the claim at the level it was made. The same decomposition now runs on
# `kodsx-ms1-q1-k300`, depth 300 with the keep, the best SCIEX arm measured. If the account is right
# the never-scored share must fall well below 25.7 % and the accepted share must rise from 44.0 %.
#
# Prediction, written before the numbers. Never scored falls to between 10 and 18 %, because depth 300
# triples the candidate pool but the windows are still wide and there is no ion mobility. Accepted
# rises to between 55 and 62 %, consistent with 53,548 precursors for each run against the baseline's
# 38,316. If instead never-scored stays near 25 % while accepted rises, the gain came from ranking and
# the column account of this vendor is wrong.
# Second vendor for the column claim. The chain above measured the depth flag's mechanism on SCIEX
# only, and one dataset is not a general claim. The diaPASEF root holds a matched pair from one binary
# at one slice, `andes` at depth 100 and `retr-ms1-k300` at depth 300, so the same reading costs two
# short jobs.
#
# Prediction, written before the numbers. Depth is not a vendor-specific mechanism, so the never-scored
# column must fall here too, by at least 5 points, and it must account for most of the rise in the
# accepted column while the far column rises. The failure mode that matters: if never scored is flat
# while accepted rises, the SCIEX result was a property of that vendor and the depth body must say so.
# This set at eight slices and depth 300 already reads 4.9 % never scored, so at one slice and depth 100
# the starting figure should be clearly higher than that.
#
# Third use: test the published explanation for the decay. Both PR bodies say the depth gain falls as
# the mobility slice count rises because a thinner slice puts fewer candidates in front of the cut. At
# column level that is a testable claim, not a figure of speech: it predicts the never-scored column at
# depth 100 shrinks as slices rise, so depth has less left to recover. The grid is slices 1, 4 and 8
# against depth 100 and 300, six arms, of which the 1-slice pair is already read.
#
# Prediction, written before the numbers. Never scored at depth 100 falls from 16.7 % at one slice to
# roughly 8 to 11 % at four and 6 to 9 % at eight, and the depth-driven fall in that column shrinks from
# 10.8 points to a few points. The failure mode that matters: if never scored at depth 100 is still near
# 16 % at eight slices, the published explanation is wrong and the decay comes from somewhere else, most
# likely the added candidates being ranked worse when the slice is thin.
set -uo pipefail
NR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/pr654-r96
O=$NR/eval/sxsplit; mkdir -p $O
export ARM TAG ARMROOT DS REFROOT
# One output file for each arm. The chain needs three arms on one plot: the new binary at depth 100
# with the keep off, the same binary at depth 300, and depth 300 with the keep. A fixed name would
# overwrite the arm measured before it.
OUT=${OUT:-after-flags}
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/$OUT.md 2>&1
import glob, os
import pandas as pd

R = "/nfs/research/juan/singj/pr654/r96"
# The arms are not all on one filesystem. The baseline arms sit under R on /nfs. The build-slot arms
# from the later rounds sit on /hps/nobackup. DIA-NN's report stays under R in both cases, so the arm
# root and the reference root are separate variables. Reading one root was why the first attempt at
# this measurement reported "no runs matched" against a directory that plainly held the run.
AR = os.environ.get("ARMROOT", R)
# The reference root moves with the dataset as well. DIA-NN's SCIEX report is under R, and its
# CI-diapasef report is under the multibench root on /hps/nobackup. A missing reference is silent in
# the worst way: the first diaPASEF submission passed a directory guard only because the guard sent
# its own error to /dev/null, which is the same mistake as trusting a silent waiter.
RR = os.environ.get("REFROOT", R)
DS = os.environ.get("DS", "PXD002952")
ARM = os.environ.get("ARM", "andes")
TAG = os.environ.get("TAG", "default depth, one slice")
D = f"{AR}/{ARM}/{DS}"
DN = f"{RR}/diann/{DS}/report.parquet"
if not os.path.exists(DN):
    DN = f"{RR}/diann/{DS}/report-first-pass.parquet"
if not os.path.exists(DN):
    raise SystemExit(f"no DIA-NN reference for {DS} under {RR}/diann, refusing to report a split with "
                     f"no reference to split against")
if not os.path.isdir(D):
    raise SystemExit(f"no arm directory {D}, check ARMROOT")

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

print(f"# {DS}: where the gap lives\n")
print(f"Arm `{ARM}`, {TAG}. DIA-NN report: `{os.path.basename(DN)}`.\n")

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
