#!/usr/bin/env python3
"""Write deterministic tryptic-like peptide/charge rows for Foundation benchmarks."""
import argparse
import random

p = argparse.ArgumentParser()
p.add_argument("-n", type=int, default=2000)
p.add_argument("-o", "--output", default="foundation-peptides.tsv")
a = p.parse_args()
rng = random.Random(20261216)
aa = "ACDEFGHIKLMNPQRSTVWY"
with open(a.output, "w") as f:
    f.write("peptide\tcharge\n")
    for _ in range(a.n):
        length = rng.randint(7, 32)
        seq = "".join(rng.choice(aa) for _ in range(length - 1))
        seq += rng.choice("KR")
        f.write(f"{seq}\t{rng.randint(2, 4)}\n")
print(f"wrote {a.n} peptides to {a.output}")
