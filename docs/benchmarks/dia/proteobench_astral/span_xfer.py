"""Split the unmoved matched set of span_stages.py by evidence: precursors whose matched rows are
all own identifications in both arms, against those with a transferred row in either arm.

Usage: span_xfer.py CONTROL_DIR ARM_DIR STUDY SEED
"""
import json
import os
import sys

import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ion_arms import species  # noqa: E402
from span_moves import KEY, MOVE_MIN  # noqa: E402
from span_stages import pass2, ratio_err  # noqa: E402


def main():
    cdir, adir, study, seed = sys.argv[1:5]
    fin = lambda d: pq.read_table(os.path.join(d, f"fin_s{seed}", "rt", "stable0.5.dia_quant.parquet")).to_pandas()
    c, a = fin(cdir), fin(adir)
    rows = c.merge(a, on=["filename"] + KEY, suffixes=("_c", "_a"))
    rows = rows[(rows.quantity_normalized_c > 0) & (rows.quantity_normalized_a > 0)]
    rows = rows.merge(pass2(cdir), on=["filename"] + KEY, how="left").merge(
        pass2(adir), on=["filename"] + KEY, how="left", suffixes=("_pc", "_pa"))
    moved = (rows.p2_rtstar_pc - rows.p2_rtstar_pa).abs() > MOVE_MIN
    mk = set(map(tuple, rows.loc[moved, KEY].values))
    rows = rows[[tuple(k) not in mk for k in rows[KEY].values]]
    xf = (rows.evidence_type_c != "identified") | (rows.evidence_type_a != "identified")
    xk = set(map(tuple, rows.loc[xf, KEY].values))
    has_x = [tuple(k) in xk for k in rows[KEY].values]
    sp = rows.drop_duplicates(KEY).set_index(KEY).proteins_c.map(species)
    out = {"study": study, "seed": seed, "evidence_differs": int(((rows.evidence_type_c != rows.evidence_type_a)).sum())}
    for name, sub in {"own_only": rows[[not h for h in has_x]], "with_transfer": rows[has_x]}.items():
        out[name] = {st: {"control": ratio_err(sub, cc, sp, True), "arm": ratio_err(sub, ac, sp, True)}
                     for st, (cc, ac) in {"final_quantity": ("quantity_c", "quantity_a")}.items()}
    print(json.dumps(out))


if __name__ == "__main__":
    main()
