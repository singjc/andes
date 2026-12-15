import sys, csv
csv.field_size_limit(10**9)
def load(p):
    with open(p) as f: return {r['psm_id']: r for r in csv.DictReader(f, delimiter='\t')}
a, b = load(sys.argv[1]), load(sys.argv[2])
si = {k for k in a if a[k]['site_ions'] != b[k]['site_ions'] or a[k]['matched_ions'] != b[k]['matched_ions']}
bs = {k for k in a if a[k]['best_sites'] != b[k]['best_sites']}
print('ion-set changed', len(si), 'best changed', len(bs), 'both', len(si & bs))
import statistics
d = [abs(float(a[k]['best_prob']) - float(b[k]['best_prob'])) for k in a]
print('best_prob |delta| median %.2e max %.3f' % (statistics.median(d), max(d)))
for k in sorted(bs):
    r, s = a[k], b[k]
    print(r['peptide'][:40], r['reported_sites'], r['best_sites'], '->', s['best_sites'], r['best_prob'], '->', s['best_prob'], 'q', r['ipf_q'], '->', s['ipf_q'], 'ions', r['site_ions'], s['site_ions'], k in si)
