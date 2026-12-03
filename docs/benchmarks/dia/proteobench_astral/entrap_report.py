"""Count entrapment in actual finalized run-precursor rows, including absent quantities."""
import argparse
import json
import math
import re

import pandas as pd
import pyarrow.parquet as pq


KEY = ["filename", "peptide", "charge"]
REQUIRED = KEY + ["proteins", "evidence_type", "q_value"]
QUANTITIES = ["quantity", "quantity_frag", "quantity_ms1", "quantity_normalized"]


def protein_category(value, tag):
    proteins = [p.strip() for p in re.split(r"[;,\t]", value) if p.strip()]
    if not proteins:
        return "unassigned"
    tagged = [tag in p for p in proteins]
    if all(tagged):
        return "entrapment"
    if any(tagged):
        return "mixed_ambiguous"
    if any(p.startswith(("Cont_", "CON__", "sp|CON_")) or "contaminant" in p.lower()
           for p in proteins):
        return "contaminant"
    return "real"


def evaluate_table(table, *, ratio, cutoff, tag, arm, seed):
    """The ratio is the entrapment-to-real target search-space ratio, not a fit."""
    if not math.isfinite(ratio) or ratio <= 0:
        raise ValueError("ratio must be finite and positive")
    if not math.isfinite(cutoff) or not 0 <= cutoff <= 1:
        raise ValueError("cutoff must be finite and in [0, 1]")
    if not tag:
        raise ValueError("entrapment tag must not be empty")
    missing = set(REQUIRED) - set(table.columns)
    if missing:
        raise ValueError(f"missing required columns: {sorted(missing)}")
    if table[REQUIRED].isna().any().any():
        raise ValueError("null identification fields")
    if not table.q_value.between(0, 1).all():
        raise ValueError("q_value must be finite and in [0, 1]")
    if not table.evidence_type.isin(["identified", "transfer"]).all():
        raise ValueError("unknown evidence_type")
    if table.duplicated(KEY).any():
        raise ValueError("duplicate finalized run-precursor key")
    if not table.charge.gt(0).all() or not table.charge.mod(1).eq(0).all():
        raise ValueError("charge must be a positive integer")
    if any(not table[column].str.strip().ne("").all() for column in KEY[:2]):
        raise ValueError("empty filename or peptide")
    accepted = table.loc[table.q_value <= cutoff].copy()
    accepted["category"] = accepted.proteins.map(lambda p: protein_category(p, tag))
    records = []
    scopes = [("pooled", accepted)] + [
        (run, accepted.loc[accepted.filename == run]) for run in sorted(table.filename.unique())]
    for scope, rows in scopes:
        classes = [("pooled", rows), ("own", rows.loc[rows.evidence_type == "identified"]),
                   ("transfer", rows.loc[rows.evidence_type == "transfer"])]
        for name, subset in classes:
            n = len(subset)
            e = int(subset.category.eq("entrapment").sum())
            records.append({
                "arm": arm, "seed": seed, "scope": scope, "class": name,
                "N": n, "E": e, "FDP_c": e * (1 + 1 / ratio) / n if n else None,
                "ratio": ratio, "cutoff": cutoff, "tag": tag,
                "categories": {k: int(v) for k, v in subset.category.value_counts().items()},
                "missing_quantity_by_column": {
                    column: int(subset[column].isna().sum()) if column in subset else None
                    for column in QUANTITIES},
            })
    return records


def evaluate(path, **kwargs):
    columns = pq.read_schema(path).names
    selected = REQUIRED + [column for column in QUANTITIES if column in columns]
    return evaluate_table(pd.read_parquet(path, columns=selected), **kwargs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parquet")
    parser.add_argument("--ratio", type=float, required=True)
    parser.add_argument("--cutoff", type=float, required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--arm", required=True)
    parser.add_argument("--seed", type=int, required=True)
    args = vars(parser.parse_args())
    path = args.pop("parquet")
    for record in evaluate(path, **args):
        print(json.dumps(record, allow_nan=False, sort_keys=True))


if __name__ == "__main__":
    main()
