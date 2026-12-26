"""PSMs and peptides at q <= 0.01 of a Percolator PSM table, and with an entrapment database the
largest score-ranked set whose combined entrapment FDP, (entrapment hits / PSMs) x (1 + T/E), is at
most 1%, with the nominal set's FDP.

    python3 entrapment_fdp.py <target.psms.txt> <T/E, or -1 without entrapment>
"""
import csv,sys,re
te=float(sys.argv[2]); rows=[]
def pep(s):
    m=re.match(r"^[^.]?\.(.*)\.[^.]?$",s); s=m.group(1) if m else s
    return re.sub(r"\[[^\]]*\]","",s).translate({ord(c):None for c in "-n"}).upper()
with open(sys.argv[1]) as f:
    r=csv.reader(f,delimiter="\t"); h=next(r); q=h.index("q-value"); sc=h.index("score"); pp=h.index("peptide")
    for x in r: rows.append((float(x[sc]), float(x[q]), any("ENTRAP_" in p for p in x[pp+1:]), re.sub(r"[^A-Z]","",pep(x[pp]))))
rows.sort(key=lambda t:-t[0]); acc=[t for t in rows if t[1]<=0.01]
nom=f"nominal {len(acc)}/{len({t[3] for t in acc})}"
if te<0: print(nom); sys.exit()
n=e=best=0
for s,qq,a,_ in rows:
    n+=1; e+=a
    if e/n*(1+te)<=0.01: best=n
ent=sum(t[2] for t in acc)
print(f"{best}/{len({t[3] for t in rows[:best]})} ({nom} at {100*ent/max(1,len(acc))*(1+te):.2f}%)")
