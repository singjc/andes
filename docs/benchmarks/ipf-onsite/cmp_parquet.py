"""cmp_parquet.py A B: compare two parquet files column by column; print the columns that differ."""
import sys
import pyarrow.parquet as pq

a, b = pq.read_table(sys.argv[1]), pq.read_table(sys.argv[2])
if a.schema.remove_metadata() != b.schema.remove_metadata():
    print("schema differs"); sys.exit(1)
if a.num_rows != b.num_rows:
    print(f"rows {a.num_rows} vs {b.num_rows}"); sys.exit(1)
bad = [c for c in a.column_names if not a[c].equals(b[c])]
for c in bad:
    x, y = a[c].to_pylist(), b[c].to_pylist()
    d = [(i, x[i], y[i]) for i in range(len(x)) if x[i] != y[i]][:3]
    print(f"column {c}: {sum(1 for i in range(len(x)) if x[i] != y[i])} rows differ, e.g. {d}")
ma, mb = a.schema.metadata or {}, b.schema.metadata or {}
for k in sorted(set(ma) | set(mb)):
    if ma.get(k) != mb.get(k):
        print(f"metadata {k!r} differs")
print(f"{a.num_rows} rows, {len(a.column_names)} columns, {len(bad)} differing columns")
