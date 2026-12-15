import sys, csv
csv.field_size_limit(10**9)
def load(p):
    with open(p) as f:
        r = csv.DictReader(f, delimiter='\t'); return {row['psm_id']: row for row in r}
a, b = load(sys.argv[1]), load(sys.argv[2])
print('rows', len(a), len(b), 'ids equal', a.keys() == b.keys())
cols = [c for c in next(iter(a.values())).keys() if c != 'psm_id']
diff = {c: 0 for c in cols}; anyd = 0; ex = []
for k in a:
    if k not in b: continue
    d = [c for c in cols if a[k][c] != b[k][c]]
    for c in d: diff[c] += 1
    if d:
        anyd += 1
        if len(ex) < 4: ex.append((k, {c: (a[k][c][:80], b[k][c][:80]) for c in d if c not in ('forms_debug', 'ions_debug')}))
print('rows differing', anyd); print({c: n for c, n in diff.items() if n})
for e in ex: print(e)
def acc(t, q=0.01):
    s = [r for r in t.values() if float(r['ipf_q']) <= q]
    return len(s), sum(r['best_sites'] == r['reported_sites'] for r in s)
for q in (0.01, 0.05):
    print('ipf_q<=', q, 'main (n, best==reported)', acc(a, q), 'new', acc(b, q))
