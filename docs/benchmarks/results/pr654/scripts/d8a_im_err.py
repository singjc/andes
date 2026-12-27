"""How far a D8a identification's measured 1/K0 is from its predicted 1/K0.

Reads the `main-ms8-im` study PIN, which carries `p2_im_err`, the absolute
difference between a row's measured apex 1/K0 and its calibrated predicted 1/K0 in
units of the run's robust spread (`sigma`, capped at 10). The run log gives sigma,
so the column converts back to Vs/cm2.

The question: do confident identifications sit close to their predicted 1/K0? If
they do, the predicted-mobility gate failed because an identification's scan is
not in the precursor's own mobility slice. If they do not, the prediction itself is
the problem.

Usage: python d8a_im_err.py <study.pin> <percolator.target.psms.txt> <sigma_vs_cm2>
"""

import sys
from collections import Counter


def names_for(header: str) -> list[str]:
    return header.rstrip("\n").split("\t")


def confident_ids(psms: str, q_max: float = 0.01) -> set[str]:
    """PSMIds of the rows at `q_max` or better in a percolator target file."""
    keep = set()
    with open(psms) as f:
        cols = names_for(f.readline())
        i_id, i_q = cols.index("PSMId"), cols.index("q-value")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > max(i_id, i_q) and float(p[i_q]) <= q_max:
                keep.add(p[i_id])
    if not keep:
        raise SystemExit(f"{psms}: no rows at q <= {q_max}")
    return keep


def main() -> None:
    pin, psms, sigma = sys.argv[1], sys.argv[2], float(sys.argv[3])
    keep = confident_ids(psms)
    with open(pin) as f:
        cols = names_for(f.readline())
        try:
            i_err = cols.index("p2_im_err")
            i_miss = cols.index("p2_im_missing")
            i_label = cols.index("Label")
            i_spec = cols.index("SpecId")
        except ValueError as e:
            raise SystemExit(f"{pin}: {e}; columns {cols[:8]} ...") from e
        hist: Counter[int] = Counter()
        n_t = n_miss = 0
        vals = []
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(i_err, i_miss, i_label, i_spec):
                continue
            if p[i_label] != "1" or p[i_spec] not in keep:
                continue
            n_t += 1
            if p[i_miss] == "1":
                n_miss += 1
                continue
            v = float(p[i_err])
            vals.append(v)
            hist[min(int(v), 10)] += 1
    vals.sort()
    if not vals:
        raise SystemExit("no confident target rows with p2_im_err")

    def q(p: float) -> float:
        return vals[min(len(vals) - 1, int(p * len(vals)))]

    print(f"{pin}")
    print(f"confident target rows {n_t}, no prediction or no apex {n_miss}")
    print(f"sigma {sigma:.4f} Vs/cm2")
    for p in (0.5, 0.75, 0.9, 0.95, 0.99):
        print(f"  q{int(p * 100)} |measured - predicted| = {q(p):.2f} sigma"
              f" = {q(p) * sigma:.4f} Vs/cm2")
    over = sum(n for s, n in hist.items() if s * sigma > 0.1)
    print(f"  rows over 0.1 Vs/cm2 from their prediction: {over} of {len(vals)}"
          f" ({over / len(vals):.1%})")


if __name__ == "__main__":
    main()
