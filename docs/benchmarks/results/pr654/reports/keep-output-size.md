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
