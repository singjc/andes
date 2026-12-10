# SCIEX DIA datasets for PR 654 benchmark

| PXD | Instrument | Selected runs | Sample | Target and FDRBench FASTA | Staging |
|---|---|---|---|---|---|
| PXD015912 | SCIEX TripleTOF 6600 SWATH | 6 D10 runs, paired `.wiff` and `.wiff.scan` files from 180807 and 180821 acquisitions | Mixed-species SWATH: 50% ovary / 50% yeast, plus HEK293T controls. The parent study contains six mixture levels and controls | `$P/fasta/hye.fasta`, `$P/fasta/hye_fdrbench.fasta` | Copied from the existing codon D10 staging job to `$W/sciex/PXD015912/`; SHA256 recorded there |
| PXD030304 | SCIEX TripleTOF 6600 SWATH | 3 HeLa runs, selected from the PR 654 SCIEX regression dataset | HeLa cell lysate SWATH | `$P/fasta/human.fasta`, `$P/fasta/human_fdrbench.fasta` | PRIDE July 2022 manifest confirmed. Raw inputs are archive ZIPs, including `190922.zip` (714 MB), `190614.zip` (6.3 GB), and `190704.zip` (7.9 GB); exact FTP URLs are recorded in the local PRIDE snapshot |
| PXD002952 | SCIEX TripleTOF HYE SWATH | 3 runs, one representative run per HYE mixture level | LFQbench HYE mixed species with known human/yeast/*E. coli* composition ratios | `$P/fasta/hye.fasta`, `$P/fasta/hye_fdrbench.fasta` | PRIDE September 2016 manifest confirmed. Three complete paired TripleTOF 6600 runs are staged at `$W/sciex/PXD002952/` with `SHA256SUMS`; files include `HYE124_TTOF6600_32fix_lgillet_I150211_002/003/004` `.wiff` plus `.wiff.scan` companions. |

The D10 accession is PXD015912. For every run, the raw `.wiff` file must remain paired with its companion `.wiff.scan` file. The FDRBench files are the protein-level entrapment FASTAs generated from the corresponding target FASTAs in the existing benchmark preparation, with provenance in `$P/fasta/fdrbench_*.log`.
