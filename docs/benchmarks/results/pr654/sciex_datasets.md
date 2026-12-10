# SCIEX DIA datasets for PR 654

This table records the SCIEX inputs selected for the PR 654 comparison. Raw files are staged under the shared cluster work directory when the `status` column says staged. FASTA paths are on codon under `/nfs/research/juan/singj/opendia/pridebench-20261130/fasta/`.

| Dataset | Instrument / acquisition | Runs | Sample | FASTA | Status |
|---|---|---:|---|---|---|
| D10 (accession to confirm from the OpenDIA manifest) | SCIEX TripleTOF SWATH, `.wiff` | 6-run subset of 48 files | HEK-QCS and 8-D1 QC/sample SWATH files already present in the OpenDIA benchmark | `hye_fdrbench.fasta` pending confirmation; use `human_fdrbench.fasta` if the manifest identifies D10 as human-only | Existing on codon at `$P/data/D10`; accession and checksums still to be recovered from the source manifest |
| PXD030304 | SCIEX TripleTOF 6600, DIA/SWATH | 3 to 6 runs | Human cancer-cell-line / HeLa-style SCIEX DIA benchmark set used in the PR 654 plan | `human_fdrbench.fasta` | Planned PRIDE staging |
| PXD002952 | SCIEX TripleTOF 6600, variable-window SWATH | 3 to 6 HYE runs | LFQBench HYE124 mixed human, yeast and *E. coli* mixture with known composition ratios | `hye_fdrbench.fasta` | Planned PRIDE staging |

## Reproduction notes

- The shared benchmark work directory is `/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/sciex/`.
- D10 contains 48 `.wiff` files and corresponding `.wiff.scan` companions. Representative names include `180809_HEK-QCS_000F2_000F3_M06_S_1.wiff` and `180830_8-D1_000EZ_000SR_M05_S_2.wiff`.
- For each downloaded accession, retain the PRIDE file list, source URL, byte size, SHA-256 checksums, and the exact subset of runs used. Heavy transfers and conversions must run through `sbatch`, not on the codon login node.
- The FDRBench FASTA is the protein-level entrapment database already generated for the corresponding species mixture. Record the generator log beside the FASTA before running tools.
- DIA-NN and OpenDIA may require mzML conversion if their SCIEX reader cannot open `.wiff`; retain the `msconvert` command and conversion logs.

## Dataset selection rationale

PXD002952 is retained as the preferred mixed-species set because LFQBench HYE124 has a defined human/yeast/*E. coli* composition and was acquired on a SCIEX TripleTOF platform. PXD030304 provides a human SCIEX DIA case aligned with the PR 654 discussion. D10 is the locally available 48-file SCIEX collection and should be included once its accession and sample mapping are confirmed from the original OpenDIA manifest.
