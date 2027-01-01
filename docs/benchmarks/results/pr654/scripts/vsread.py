import json, sys
sys.path.insert(0, '/home/singjc/Documents/github/andes-pr654bench/docs/benchmarks/results/pr654/scripts')
from nfread import curve, at_fdp

PAIRS = [('msd-ms1-q0', 'vs-ms1-q0'), ('msd-ms0-q0', 'vs-ms0-q0'), ('msd-ms0-q0-s7', 'vs-ms0-q0-s7'),
         ('main07-ms1-q0', 'ship-msx-q0'), ('msd-ms0-q0', 'ship-msx-q0'), ('main07-ms20-q0', 'ship-msx-q0'),
         ('msd-ms1-q0-s7', 'vs-ms1-q0-s7'), ('msd-ms0-q0', 'vsmz-ms0-q0'), ('vs-ms0-q0', 'vsmz-ms0-q0'),
         ('msd-ms1-q0', 'vsmz-ms1-q0'), ('vs-ms1-q0', 'vsmz-ms1-q0')]
for f in sys.argv[1:]:
    arms = {a['label']: a for a in json.load(open(f))}
    print('==', f.split('/')[-1], list(arms))
    C = {k: curve(a) for k, a in arms.items()}
    for k, a in arms.items():
        t = a['time']
        print(f"  {k:12s}", ' '.join(f"a{al}:N={v[0]:.0f},fdp={v[1]:.4f}" for al, v in C[k].items() if al in (0.005, 0.01)),
              f"wall={t['wall_s'] / 60:.0f}m rss={t['peak_rss_gb']:.0f}G eff={t.get('cpu_eff', 0):.2f}")
    for b, v in PAIRS:
        if b not in C or v not in C:
            continue
        tb, tv = arms[b]['time'], arms[v]['time']
        for al in (0.001, 0.005, 0.01):
            if al not in C[b]:
                continue
            n = at_fdp(C[v], C[b][al][1])
            s = ('%+.1f%%' % ((n / C[b][al][0] - 1) * 100)) if n else 'no match'
            print(f"  {v} vs {b} at its fdp {C[b][al][1]:.4f} (a{al}): {n and round(n)} vs {C[b][al][0]:.0f} -> {s}")
        print(f"  cost {v}/{b}: wall {tv['wall_s'] / tb['wall_s'] - 1:+.1%}, rss {tv['peak_rss_gb'] / tb['peak_rss_gb'] - 1:+.1%}")
        if 'diann' in C:
            for al in (0.005, 0.01):
                d = C['diann'][al]
                nb, nv = at_fdp(C[b], d[1]), at_fdp(C[v], d[1])
                f_ = lambda n: ('%.1f%%' % (n / d[0] * 100)) if n else 'no match'
                print(f"  at DIA-NN fdp {d[1]:.4f}: {b} {f_(nb)}, {v} {f_(nv)} of DIA-NN")
