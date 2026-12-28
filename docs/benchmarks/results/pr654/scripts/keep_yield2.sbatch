#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=200G
#SBATCH -t 06:00:00
# Do the rows the keep rule adds become the identifications, or does the gain come from the FDR
# boundary moving? This reads the rescored target PSM tables of the baseline and the keep arms, takes
# the precursors each accepts at a nominal 1 % q, and asks how many of the keep arm's new precursors
# were never in the baseline PIN at all. A precursor is (peptide, charge), as the benchmark counts it.
set -uo pipefail
O=/nfs/research/juan/singj/pr654/r96/eval/keepyield2; mkdir -p $O
unset PYTHONPATH
/hps/software/users/juan/pride/anaconda3/bin/python3 - <<'EOF' > $O/report.md 2>&1
import os, glob

R = "/nfs/research/juan/singj/pr654/r96"

def accepted(d, qmax=0.01):
    """(run, peptide, charge) accepted at q <= qmax, from the rescored target tables."""
    out = set()
    for p in glob.glob(os.path.join(d, "study.*.percolator.target.psms.txt")):
        run = os.path.basename(p)[len("study."):-len(".percolator.target.psms.txt")]
        with open(p) as f:
            h = f.readline().rstrip("\n").split("\t")
            i_q, i_pep, i_ch = h.index("q-value"), h.index("peptide"), h.index("charge")
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) <= max(i_q, i_pep, i_ch): continue
                try:
                    if float(c[i_q]) <= qmax: out.add((run, c[i_pep], c[i_ch]))
                except ValueError:
                    pass
    return out

def pin_precursors(d):
    """(run, peptide, charge) that exist as a target row in the PIN at all, at any q."""
    out = set()
    for p in glob.glob(os.path.join(d, "*.pin")):
        if os.path.basename(p).startswith("study."): continue
        run = os.path.basename(p)[:-4]
        with open(p) as f:
            h = f.readline().rstrip("\n").split("\t")
            i_lab, i_pep = h.index("Label"), h.index("Peptide")
            ch = [h.index(f"charge{z}") for z in (2, 3, 4) if f"charge{z}" in h]
            zs = [z for z in (2, 3, 4) if f"charge{z}" in h]
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) <= i_pep or c[i_lab] != "1": continue
                z = ""
                for i, zz in zip(ch, zs):
                    if c[i] == "1": z = str(zz); break
                out.add((run, c[i_pep], z))
    return out

print("# Do the added rows become the identifications?\n")
print("Precursors are (run, peptide, charge) at a nominal 1 % q from the rescored target tables.")
print("The last row asks how many of the keep arm's own new precursors had no target row at all in")
print("the baseline PIN, so no q value could ever have accepted them there.\n")

for ds, base, keep in [("D6", "retr-ms8-k300", "pkeep-ms8-q1-k300"),
                       ("CI-exploris", "retr-ms1-k300", "pkeep-ms1-q1-k300"),
                       ("D8a", "retr-ms8-k300", "pkeep-ms8-q1-k300"),
                       ("D1", "retr-ms8-k300", "pkeep-ms8-q1-k300")]:
    db, dk = f"{R}/{base}/{ds}", f"{R}/{keep}/{ds}"
    if not (os.path.isdir(db) and os.path.isdir(dk)):
        print(f"## {ds}: arm missing, skipped\n"); continue
    ab, ak = accepted(db), accepted(dk)
    gained, lost = ak - ab, ab - ak
    pb = pin_precursors(db)
    unreachable = {g for g in gained if g not in pb}
    print(f"## {ds}\n")
    print("| Quantity | Value |")
    print("|---|---|")
    print(f"| accepted without the flag | {len(ab):,} |")
    print(f"| accepted with the flag | {len(ak):,} |")
    print(f"| accepted by both | {len(ab & ak):,} |")
    print(f"| gained with the flag | {len(gained):,} |")
    print(f"| lost with the flag | {len(lost):,} |")
    if gained:
        print(f"| gained precursors absent from the baseline PIN | {len(unreachable):,} ({100.0*len(unreachable)/len(gained):.1f} %) |")
    print()
EOF
echo "report written"
