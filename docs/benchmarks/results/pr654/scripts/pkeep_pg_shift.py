"""Why does the peptide keep cost protein groups on D6 and add them on CI-exploris?

Reads both arms' per-run `protein_groups.tsv`, keeps the groups at `protein_q <=
0.01`, and compares the lead accessions. For the groups one arm has and the other
does not, it reports how many peptides and PSMs supported them, which says whether
the lost groups were thin single-peptide groups or substantial ones.

Usage: python pkeep_pg_shift.py <armA_dir> <armB_dir>
"""

import glob
import os
import sys


def groups(arm_dir: str, q_max: float = 0.01) -> dict:
    """lead accession -> (peptides, psms) summed over runs, for groups at q <= q_max."""
    out: dict[str, tuple[int, int]] = {}
    files = sorted(glob.glob(os.path.join(arm_dir, "*.protein_groups.tsv")))
    if not files:
        raise SystemExit(f"{arm_dir}: no protein_groups.tsv")
    for path in files:
        with open(path) as f:
            cols = f.readline().rstrip("\n").split("\t")
            i_lead = cols.index("lead")
            i_pep = cols.index("peptides")
            i_psm = cols.index("psms")
            i_q = cols.index("protein_q")
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) <= max(i_lead, i_pep, i_psm, i_q):
                    continue
                try:
                    if float(p[i_q]) > q_max:
                        continue
                    pep, psm = int(p[i_pep]), int(p[i_psm])
                except ValueError:
                    continue
                a, b = out.get(p[i_lead], (0, 0))
                out[p[i_lead]] = (a + pep, b + psm)
    print(f"{os.path.basename(arm_dir)} ({len(files)} runs): {len(out)} groups at q <= {q_max}")
    return out


def describe(tag: str, keys: set, src: dict) -> None:
    if not keys:
        print(f"  {tag}: none")
        return
    peps = sorted(src[k][0] for k in keys)
    psms = sorted(src[k][1] for k in keys)
    mid = len(peps) // 2
    thin = sum(1 for k in keys if src[k][0] <= 2)
    print(f"  {tag}: {len(keys)} groups, median peptides {peps[mid]}, median PSMs {psms[mid]}, "
          f"{thin} with two peptides or fewer ({thin / len(keys):.0%})")


def main() -> None:
    a, b = sys.argv[1], sys.argv[2]
    ga, gb = groups(a), groups(b)
    ka, kb = set(ga), set(gb)
    print(f"shared {len(ka & kb)}")
    describe(f"only in {os.path.basename(a)}", ka - kb, ga)
    describe(f"only in {os.path.basename(b)}", kb - ka, gb)


if __name__ == "__main__":
    main()
