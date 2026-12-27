"""Does the peptide keep make the quantities worse, or only add harder precursors?

`--dia-keep-per-peptide 1` raises the CI-exploris ratio error from 0.497 to 0.555.
Two readings: the rule degrades the quantity of precursors both arms find, or it
only adds dimmer precursors whose ratios are inherently noisier. This recomputes
`eval_bench.quant` twice over the **same** precursor set, the keys both arms
accept, so the composition effect is removed and only a real degradation can show.

Usage, from /nfs/research/juan/singj/pr654:
  python eval/pkeep_quant_shared.py <armA_dir> <armB_dir> <fasta> <design>
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))

import eval_bench as eb  # noqa: E402


def shared_keys(a: str, b: str) -> set:
    """(run, key) cells quantified at q <= ALPHA by both arms.

    Intersecting on the key alone is not enough: the arm that finds a precursor in
    more runs still fills more cells of the ratio matrix, so the composition
    difference leaks back in. Intersecting cells makes both arms average over
    exactly the same quantities.
    """
    qa, qb = eb.quantities(a, "andes"), eb.quantities(b, "andes")
    ca = set(zip(qa.run, qa.key))
    cb = set(zip(qb.run, qb.key))
    both = ca & cb
    if not both:
        raise SystemExit(f"no shared (run, precursor) cells between {a} and {b}")
    print(f"{os.path.basename(a)}: {len(ca)} cells, {qa.key.nunique()} keys")
    print(f"{os.path.basename(b)}: {len(cb)} cells, {qb.key.nunique()} keys")
    print(f"shared: {len(both)} cells")
    return both


def ratio_on(arm: str, cells: set, org, expected, cond) -> dict:
    """`eval_bench.quant` restricted to `cells`."""
    full = eb.quantities

    def only(arm_dir, tool):
        t = full(arm_dir, tool)
        return t[[c in cells for c in zip(t.run, t.key)]]

    eb.quantities = only
    try:
        return eb.quant(arm, "andes", org, expected, cond)
    finally:
        eb.quantities = full


def main() -> None:
    a, b, fasta, design = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
    expected, a_tag, b_tag = eb.DESIGNS[design]

    def tags(t):
        return (t,) if isinstance(t, str) else t

    def cond(r):
        if any(x in r for x in tags(a_tag)):
            return "A"
        return "B" if any(x in r for x in tags(b_tag)) else None

    org = eb.organisms(fasta)
    cells = shared_keys(a, b)
    for arm in (a, b):
        q = ratio_on(arm, cells, org, expected, cond)
        print(f"{os.path.basename(arm):24s} shared n {q['precursors']:6d} "
              f"|err| {q['median_abs_error']} cv {q['median_cv']}")
        for s, v in q["species"].items():
            print(f"    {s.split()[0]:12s} n {v['n']:6d} median log2 {v['median_log2']}")


if __name__ == "__main__":
    main()
