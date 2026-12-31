#!/usr/bin/env python3
"""nfread.py EVAL.json [EVAL.json ...]: read one on/off pair per grading file for the no-flag decision.

Each file is a grade96 output: a list of arm dicts, figures at arm['runs'][run]['precursor_paired'],
a list of alphas with N (precursors) and paired (paired entrapment FDP). The arm name is in
arm['label'] (arm['arm'] holds the dataset); the baseline is the arm whose name has a q0 or v0 token,
the treated arm a q1 or v1 token, wherever it sits (`kodcidp-ms8-q0-k300-s7`).

For each file this prints, per alpha 0.005 and 0.01, the mean precursors for each run and the mean
paired FDP of both arms, and one matched figure: the treated arm's count interpolated, along its own
alpha curve, to the baseline's paired FDP at alpha 0.01 and at alpha 0.005. A matched figure is reported only when the
baseline FDP lies inside the treated arm's measured FDP range, never extrapolated.

It also prints wall time and peak memory from arm['time'], and refuses a file that does not hold
exactly one baseline and one treated arm, so a grading that found no arms cannot pass as a result.
"""
import json
import sys


def curve(arm):
    """Mean N and mean paired FDP for each alpha, over the arm's runs."""
    acc = {}
    for run in arm["runs"].values():
        for row in run.get("precursor_paired") or []:
            a = row["alpha"]
            acc.setdefault(a, []).append((row["N"], row["paired"]))
    return {a: (sum(n for n, _ in v) / len(v), sum(f for _, f in v) / len(v), len(v))
            for a, v in sorted(acc.items())}


def at_fdp(c, target):
    """N at paired FDP `target` by linear interpolation between neighbouring alphas, or None."""
    pts = sorted((f, n) for n, f, _ in c.values())
    for (f0, n0), (f1, n1) in zip(pts, pts[1:]):
        if f0 <= target <= f1 and f1 > f0:
            return n0 + (n1 - n0) * (target - f0) / (f1 - f0)
    return None


def series(path, arms):
    """Arms that differ by slice count (msN in the name): each against the fewest-slice arm."""
    import re
    n = lambda a: int((re.search(r"-ms(\d+)", a["label"]) or [0, 0])[1])
    arms = sorted(arms, key=n)
    b = arms[0]
    cb = curve(b)
    print(f"## {path}: slice series ({b['arm']}), baseline {b['label']}")
    print("| arm | N at 0.005 | FDP | N at 0.01 | FDP | vs baseline at 0.01 | matched at baseline 0.01 FDP | wall min | peak GB |")
    print("|---|---|---|---|---|---|---|---|---|")
    for a in arms:
        c = curve(a)
        tm = a.get("time") or {}
        r5, r1 = c.get(0.005, (float("nan"),) * 3), c.get(0.01, (float("nan"),) * 3)
        m = at_fdp(c, cb[0.01][1]) if 0.01 in cb else None
        print(f"| {a['label']} | {r5[0]:,.0f} | {100*r5[1]:.3f} % | {r1[0]:,.0f} | {100*r1[1]:.3f} % | "
              f"{100*(r1[0]/cb[0.01][0]-1):+.1f} % | "
              + (f"{m:,.0f} ({100*(m/cb[0.01][0]-1):+.1f} %)" if m else "outside")
              + f" | {tm.get('wall_s', float('nan'))/60:.1f} | {tm.get('peak_rss_gb', float('nan')):.1f} |")
    print()


def main():
    for path in sys.argv[1:]:
        arms = json.load(open(path))
        tok = lambda a: set(a["label"].split("-"))
        base = [a for a in arms if tok(a) & {"q0", "v0"}]
        trt = [a for a in arms if tok(a) & {"q1", "v1"}]
        if len(arms) >= 2 and not trt and len({a["label"].split("-")[1] for a in arms}) == len(arms):
            series(path, arms)
            continue
        if len(base) != 1 or len(trt) != 1:
            print(f"## {path}: REFUSED, {len(arms)} arms, {len(base)} baseline, {len(trt)} treated")
            continue
        b, t = base[0], trt[0]
        cb, ct = curve(b), curve(t)
        print(f"## {path}: {b['label']} -> {t['label']} ({b['arm']})")
        print("| alpha | baseline N | FDP | treated N | FDP | change | runs |")
        print("|---|---|---|---|---|---|---|")
        for a in (0.005, 0.01):
            if a in cb and a in ct:
                (nb, fb, rb), (nt, ft, rt) = cb[a], ct[a]
                print(f"| {a} | {nb:,.0f} | {100*fb:.3f} % | {nt:,.0f} | {100*ft:.3f} % | "
                      f"{100*(nt/nb-1):+.1f} % | {rb}/{rt} |")
        for ref in (0.01, 0.005):
            if ref not in cb:
                continue
            nb, fb, _ = cb[ref]
            m = at_fdp(ct, fb)
            print(f"matched at baseline FDP {100*fb:.3f} % (its alpha {ref}): "
                  + (f"{nb:,.0f} -> {m:,.0f} ({100*(m/nb-1):+.1f} %)" if m else "outside the treated curve"))
        for x in (b, t):
            tm = x.get("time") or {}
            print(f"time {x['label']}: wall {tm.get('wall_s', float('nan'))/60:.1f} min, "
                  f"peak {tm.get('peak_rss_gb', float('nan')):.1f} GB, cpu_eff {tm.get('cpu_eff', float('nan')):.2f}")
        print()


if __name__ == "__main__":
    main()
