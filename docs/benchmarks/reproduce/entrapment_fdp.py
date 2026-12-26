"""PSMs and peptides at q <= 0.01 of a Percolator PSM table, and with an entrapment database the
largest score-ranked set whose combined entrapment FDP, (entrapment hits / PSMs) x (1 + T/E), is at
most 1%, with the nominal set's FDP. Entrapment hits follow ../entrap_common.py: every protein is
an ENTRAP_ protein, and with the search FASTA the I/L-folded peptide is in no sample protein.
entrap_common.py is read from this script's directory or its parent.

    python3 entrapment_fdp.py <target.psms.txt> <T/E, or -1 without entrapment> [search.fasta]
"""
import csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
from entrap_common import SampleSequences, all_entrapment, bare_peptide, fold_il

te = float(sys.argv[2])
rows = []
with open(sys.argv[1]) as f:
    r = csv.reader(f, delimiter="\t"); h = next(r)
    q, sc, pp, pr = h.index("q-value"), h.index("score"), h.index("peptide"), h.index("proteinIds")
    for x in r:
        rows.append((float(x[sc]), float(x[q]), te >= 0 and all_entrapment(x[pr:]), bare_peptide(x[pp])))
if len(sys.argv) > 3:
    rescued = SampleSequences(sys.argv[3]).contains_many({fold_il(t[3]) for t in rows if t[2]})
    rows = [(s, qq, a and fold_il(p) not in rescued, p) for s, qq, a, p in rows]
rows.sort(key=lambda t: -t[0]); acc = [t for t in rows if t[1] <= 0.01]
nom = f"nominal {len(acc)}/{len({t[3] for t in acc})}"
if te < 0: print(nom); sys.exit()
n = e = best = 0
for s, qq, a, _ in rows:
    n += 1; e += a
    if e / n * (1 + te) <= 0.01: best = n
ent = sum(t[2] for t in acc)
print(f"{best}/{len({t[3] for t in rows[:best]})} ({nom} at {100*ent/max(1,len(acc))*(1+te):.2f}%)")
