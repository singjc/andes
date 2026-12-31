# Keep output size at main's depth, single binary (slot pkb, ccb8fcee)

Read 2026-12-31 03:39 UTC with `du -cb <arm>/<ds>/*.pin`, `du -sb <arm>/<ds>` and `cat *.pin | wc -l`,
while the cross-run step still ran. Directory sizes are lower bounds; PIN files were complete (six per
arm). Arms: jobs 63541428/29 (PXD002952), 63541435/36 (CI-exploris), 63541432/33 (CI-astral).

| dataset | arm | PIN bytes | run directory bytes | PIN rows |
|---|---|---|---|---|
| PXD002952 | pkb-ms1-q0 | 3574063487 | 29848683836 | 4217738 |
| PXD002952 | pkb-ms1-q1 | 15949829161 | 57972731656 | 18753747 |
| CI-exploris | pkb-ms1-q0 | 2568095952 | 23788041513 | 2956302 |
| CI-exploris | pkb-ms1-q1 | 11797802332 | 44910072729 | 13568808 |
| CI-astral | pkb-ms1-q0 | 14108136011 | 98273411135 | 16497827 |
| CI-astral | pkb-ms1-q1 | 48386717494 | 160351936263 | 56441891 |

Ratios, keep on over off: PIN bytes 4.46, 4.59, 3.43; directory 1.94, 1.89, 1.63; rows 4.45, 4.59, 3.42.
GB in the PR body are 10^9 bytes.

## What the growth is made of (PXD002952, from `find -printf %s`)

| part | keep off | keep on |
|---|---|---|
| `<run>.pin` in the run directory, 6 files | 3.6 GB | 15.9 GB |
| `q/` quant directory: a second copy of the 6 PINs (real files, not hardlinks) | 3.6 GB | 15.9 GB |
| `q/` quant directory: parquet | 15.9 GB (13 files) | 12.7 GB (12 files) |
| `dia_pass2.parquet` | 8.7 GB | 8.7 GB |
| `percolator.target.psms.txt` + `.decoy.psms.txt` | 0.9 GB | 4.3 GB |

Of the +28.1 GB, the two PIN copies are +24.6 GB and the Percolator PSM tables +3.4 GB. The quant
parquet does not grow. The harness passes `--output-pin` and `--quant-dir`, so it writes the PIN twice;
a search with neither keeps one PIN by default, and `--keep-pin false` (an existing setting) removes it.
