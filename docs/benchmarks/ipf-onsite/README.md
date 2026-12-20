# IPF moved to onsite: andes output parity with upstream main

Issue bigbio/andes#656 moves the inference of peptidoforms (IPF) algorithm of `--localize ipf` to
onsite (`onsite_core::ipf`). This checks that andes gives the same results before and after.

| Build | Commit | Binary sha256 |
|---|---|---|
| `main` | bigbio/andes `2effbf34` (upstream main) | `970cffbd...88d90e4` |
| `ipf` | singjc/andes `refactor/ipf-onsite` `8584fee0`, onsite-core singjc/onsite `e2dda056` | `75cbd258...5aa37a86a3` |

Both were built on codon with `build.sbatch` (Rust 1.88 container, `--release --locked --features sciex`)
and run with `run.sbatch` on 32 CPUs, `--rescore --localize ipf --ipf-debug --predict rt,ms2`,
PIN, TSV and QPX parquet output. The modification config declares Phospho (ST) with the phosphate
loss and Phospho (Y) without, so phospho moves across S, T and Y through declared siblings.

| Case | Data | IPF path exercised | IPF rows |
|---|---|---|---|
| `dia` | PXD004573 run 13 (TripleTOF 5600+, native .wiff), 480 synthetic phosphopeptides | peak-group evidence, co-elution ion PEP, peak-group pooling | 19,008 |
| `dda` | PXD009449 ProteomeTools PTM kit phospho-Y, 3xHCD mzML, human Swiss-Prot | single-spectrum evidence, intensity-tier ion PEP | 35,648 |

## Result: identical

- Byte-identical in both cases: `ipf.tsv`, the PIN, `tsv`, `q0p0x.tsv`, protein groups, every
  Percolator output and (DIA) `dia_pass2.parquet` and the precursor PIN.
- QPX parquet (`psms`, `proteins`, `protein_groups`, `search_params`): every column of every row is
  equal (`cmp_parquet.py`, 809,959 DIA and 53,530 DDA PSM rows). The files differ only in the
  `creation_date` and `uuid` metadata.
- `statistics.parquet`: only the output paths, the command line, stage wall times and stage peak
  RSS differ (`stats_diff.py`).
- The IPF step took the same time in both builds (1.97 s DIA, 0.58 s DDA), and the run logs report
  the same ion PEP model.

Jobs (codon): build main 55487274, build ipf 55508417, runs 55508418 (main dia), 55508419 (ipf dia),
55508420 (main dda), 55508422 (ipf dda), content comparison `cmp.sbatch`.

Also run locally on the branch: `cargo clippy --locked --workspace --all-targets -- -D warnings` and
`cargo test --release --workspace` (131 test binaries, all pass, structure checks included); in onsite,
fmt, clippy and the full workspace tests, including the PyProphet parity fixture that moved there.

## Rerun after the onsite review fixes

The CodeRabbit review of bigbio/onsite#76 led to seven fixes in onsite `8db59d9` (validated
intensity tiers, no match on zero-intensity peaks, site-ion membership over the whole tolerance
window, exact cap detection, pruning of identical-modification runs, a log-space fallback for a prior
that underflows, `None` from `posterior` without likelihood). The andes branch pins it in `cb0ea870`.

| Build | Commit | Binary sha256 |
|---|---|---|
| `ipf2` | singjc/andes `refactor/ipf-onsite` `cb0ea870`, onsite-core singjc/onsite `8db59d90` | `40d2f06b...a01480e07bd68` |

Jobs (codon): build 55631978, runs 55632117 (dia), 55632118 (dda), comparison 55632119
(`cmp.sbatch ipf2`). `ipfdiff.py` and `ipfdiff2.py` compare the two `ipf.tsv` files.

- DDA: every output is identical to main, as before (`ipf.tsv` byte-identical, QPX equal in every
  column).
- DIA: the search outputs (PIN, TSV, Percolator, `dia_pass2.parquet`, precursor PIN) are
  byte-identical. `ipf.tsv` differs, and so do the IPF values in the QPX `modifications`,
  `additional_scores` and `psm_metavalues` columns of the 19,008 IPF rows.
  - The site-ion fix changes the site ions of 27 PSMs. The ion PEP model is fitted on every PSM of
    the run, so most best-placement probabilities move a little: median |change| 6e-5, max 0.010.
  - The best placement changes for 17 of 19,008 PSMs, all with an IPF q-value of 0.2 or more
    (16 at 1.0).
  - Calls at IPF q <= 1%: 5,204 (main) and 5,203 (ipf2). At 5%: 7,698 and 7,699.
  - These are counts, not accuracy. Site accuracy against the known sites of the synthetic
    peptides was not measured.

## Cleanup

After the comparisons above, the QPX bundles of all six runs and the full outputs of the
superseded `ipf` build were deleted from `$N/runs` (57 GB to 8.6 GB). Kept: every `ipf.tsv`, run
log, `statistics.parquet` and binary sha256, and the `main` and `ipf2` search outputs. Rerunning
needs `build.sbatch` plus `run.sbatch` again.
