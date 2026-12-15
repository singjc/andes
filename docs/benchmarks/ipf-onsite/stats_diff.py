"""stats_diff.py A B: the rows of two statistics.parquet files that differ, with every column."""
import sys
import pyarrow.parquet as pq

a, b = pq.read_table(sys.argv[1]).to_pylist(), pq.read_table(sys.argv[2]).to_pylist()
for x, y in zip(a, b):
    if x != y:
        keys = {k: v for k, v in x.items() if k not in ("value", "number")}
        print(keys, "|", x.get("number"), "vs", y.get("number"))
