#!/bin/bash
#SBATCH -p standard
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 1:00:00
# pgcmp.sbatch A B DS: compares study.pg.parquet of arms A and B on DS: schema metadata, then the
# table as written and sorted by every column, so a difference is placed in metadata, row order or
# content.
unset PYTHONPATH
R=/nfs/research/juan/singj/pr654/r96
# The base anaconda3 python carries pandas and pyarrow (as in grade96.sbatch).
PY=/hps/software/users/juan/pride/anaconda3/bin/python3
$PY - "$R/$1/$3/study.pg.parquet" "$R/$2/$3/study.pg.parquet" <<'EOF'
import sys
import pyarrow.parquet as pq
a, b = (pq.read_table(p) for p in sys.argv[1:3])
ma, mb = a.schema.metadata or {}, b.schema.metadata or {}
print('rows', a.num_rows, b.num_rows, 'cols', a.num_columns, b.num_columns)
print('schema equal (no metadata):', a.schema.remove_metadata().equals(b.schema.remove_metadata()))
for k in sorted(set(ma) | set(mb)):
    if ma.get(k) != mb.get(k):
        print('metadata differs:', k, (ma.get(k) or b'')[:120], '|', (mb.get(k) or b'')[:120])
print('table equal as written:', a.replace_schema_metadata(None).equals(b.replace_schema_metadata(None)))
da, db = a.to_pandas(), b.to_pandas()
cols = [c for c in da.columns if da[c].map(lambda v: isinstance(v, (list, tuple)) or hasattr(v, '__len__') and not isinstance(v, str)).sum() == 0]
sa = da.sort_values(cols).reset_index(drop=True).astype(str)
sb = db.sort_values(cols).reset_index(drop=True).astype(str)
print('table equal after sorting:', sa.equals(sb))
if not sa.equals(sb) and sa.shape == sb.shape:
    for c in sa.columns:
        n = (sa[c] != sb[c]).sum()
        if n:
            print('column', c, 'differs in', n, 'rows; first:', sa[c][sa[c] != sb[c]].head(2).tolist(), sb[c][sa[c] != sb[c]].head(2).tolist())
EOF
