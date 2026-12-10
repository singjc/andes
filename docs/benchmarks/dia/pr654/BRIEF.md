# PR 654 multi-dataset benchmark: andes vs OpenDIA vs DIA-NN (shared brief for every worker)

User request: test andes PR https://github.com/bigbio/andes/pull/654 (head 43f29f52, base main 3ffa27cd) on the ~10
datasets on codon that the OpenDIA benchmark uses, run DIA-NN (latest academic release, its default recommended
settings) and OpenDIA on the same data, so there are results for all three tools; add 2-3 SCIEX DIA datasets.

## Access and rules (read before doing anything)
- Cluster: run commands on codon as pst_prd with `~/.jcode/scratch/pridebench/cx.sh '<command>'` (non-interactive).
  Upload a local file: `ssh codon "cat > <remote path>" < <local file>` (writes as user sing; put such files under
  /nfs/research/juan/singj/... which sing owns, then copy as pst_prd if needed).
- Use compute nodes (sbatch), never heavy work on the login node. sbatch `--wrap` strings do not expand shell
  variables you set locally: put jobs in script files. Thermo .raw reading by andes needs
  `export DOTNET_ROOT=/homes/pst_prd/.dotnet`.
- One poller per lane at most; no duplicate jobs. Record job IDs, binary sha, commits, node CPU model.
- Local repo worktree for scripts/results: /home/singjc/Documents/github/andes-pr654bench (branch exp/pr654-bench).
  Never edit /home/singjc/Documents/github/andes (root checkout). Commit only your own files
  (`git add <your paths>`; retry if index.lock is busy), push with `git push fork exp/pr654-bench`.
  Put scripts under docs/benchmarks/dia/pr654/ and results under docs/benchmarks/results/pr654/.
  The structure test forbids site paths in committed text on main, this is an experiment branch: fine.
- Edit files with edit/apply_patch, not sed -i. No em dashes. Plain-language summaries with tables.
- Agreement with DIA-NN is not truth; nominal 1% q is not measured FDP. Report negative results honestly.
- Shared cluster work dir: W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench
  with subdirs andes/, diann/, opendia/, sciex/, eval/, logs/, scripts/. Create your own subdir only.
  /hps/nobackup is READ-ONLY on the codon login node: write there only from jobs (sbatch or a short
  `srun -t 0:05:00 --mem=1G -c 1 bash -c '...'`). Small scripts can be staged in /nfs/research/juan/singj/pr654/.

## Datasets (OpenDIA benchmark, already on codon)
P=/nfs/research/juan/singj/opendia/pridebench-20261130 (data/, fasta/, eval/, scripts/run_bench.sbatch, runs/, results/)
CI=/nfs/research/juan/singj/opendia/ci-benchmark (README.md, files.tsv, data/, fasta/, runs/0.1.0-alpha.3, results/)
Dataset definitions, inputs and FASTA per dataset are in $P/scripts/run_bench.sbatch (case statements) and $CI/README.md:

| Set | Instrument | Runs | FASTA (FDRBench entrapment, r = 1) |
|---|---|---|---|
| D1 | timsTOF Pro diaPASEF HYE, PXD028735 | 3 (.d) | $P/fasta/hye_fdrbench.fasta |
| D2 | Orbitrap AIF HYE, PXD028735 | 4 (.raw) | hye |
| D3 | Exploris 480 HYE 500 ng, PXD046444 | 4 | hye |
| D4 | Orbitrap Astral HEK293T 100/300/1000 ng, PXD046283 | 3 | human |
| D5 | Astral mouse, PXD088052 | 3 | mouse |
| D6 | timsTOF low load HYE (first run of 4 loads) | 4 (.d) | hye |
| D7 | Astral TE 15 min 50 ng HE, PXD071205 | 3 | he |
| D8a | timsTOF HeLa 400 ng high speed (one run) | 1 (.d) | human |
| CI-diapasef | timsTOF diaPASEF HYE, 3 A + 3 B | 6 | $CI/fasta/hye_fdrbench.fasta |
| CI-exploris | Exploris HYE 3 A + 3 B | 6 | CI hye |
| CI-astral | Astral 200 ng 30 min HYE 3 A + 3 B | 6 | CI hye |
| D10 (SCIEX, wiff) | on codon: $P/data/D10 (48 wiff, PXD to identify) | subset | to decide |
D9 and D11 are downloaded but not in the OpenDIA benchmark; skip unless time allows.
Existing results: OpenDIA (dev stack sif, Nov 30) and DIA-NN 2.2.0 in $P/runs/<DS>_{od,dn}_native and
$P/results/EVAL*.txt; OpenDIA release 0.1.0-alpha.3 on the CI sets in $CI/runs and $CI/results.
Evaluator: $P/eval/eval_bench.py (+ paired.py) grades OpenDIA precursors.tsv and DIA-NN report.parquet the same way
against the FDRBench FASTA: per run at the tool's own run-level q <= 0.01, precursor/peptide/protein/protein-group
counts and entrapment FDP (lower, combined, paired). The eval lane extends it to andes output.

## Tools
- andes PR 654: bundle /home/singjc/.jcode/scratch/pr654/pr654.bundle (HEAD 43f29f52). Build on a compute node with
  XR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-12_02_run_experiment-runner;
  `bash $XR/tools/build.sh pr654 43f29f529398800b01c10d3dc24ddd2255a18946 <bundle on cluster>` (features thermo timstof
  sciex; copy an existing warm target dir first, e.g. `cp -a $XR/target/pkspan2 $XR/target/pr654`). Binary lands
  in $XR/bin/pr654/andes. Also build main 3ffa27cd as slot `main654` for a baseline only if time allows.
  Recommended andes DIA run per dataset (multi-run study): per run `andes --spectrum <file> --database <fasta> --dia
  --model <instrument model> --predict rt,ms2 --rescore --quant-dir <q> --output-pin <pin> ...`, then
  `andes quant extract --quant-dir <q> --run <run>` per run, then `andes quant finalize --quant-dir <q> -o <stem>
  --database <fasta> --seed 42`. See an example in the andes-span2 worktree
  docs/benchmarks/dia/proteobench_astral/e79.sh. Check `andes --help` for the model per instrument.
- DIA-NN: latest academic release is 2.7.0 (main channel since 2026-10-16; 2.8 is Enterprise only). Existing
  2.2.0 sif: $P/sif/diann-2.2.0-dotnetsdk.sif; 2.5.0 at /hps/software/users/juan/pride/ananth/diann-2.5.0.
- OpenDIA: latest release engine $CI/engines/0.1.0-alpha.3/opendia-engine-0.1.0-alpha.3-linux-x64 (run via
  $CI/scripts/run.sbatch, sif $CI/sif/ubuntu-24.04.sif); bench sifs in $P/sif.
- Bundle on cluster: /nfs/research/juan/singj/pr654/pr654.bundle

## Resource and search-space standard (replaces the 16-CPU standard, 11:00)
One launcher runs every tool on every dataset: `bench96.sbatch TOOL DS` (in this directory, copy at
/nfs/research/juan/singj/pr654/bench96.sbatch, logs in /nfs/research/juan/singj/pr654/logs96, outputs in `$W/r96/TOOL/DS`).
- Resources: `-c 96 --mem=400G -p standard --constraint=amd&local_3500g` (128-CPU AMD EPYC 9555 nodes), 96 threads in
  every step, OpenDIA `-memory_limit 400`. The whole job runs under GNU `time -v`; CPU efficiency = (user + sys) / (wall x 96).
- Search space: FDRBench entrapment FASTA, trypsin cleaving before P, 1 missed cleavage, length 7-30, charge 2-4,
  Carbamidomethyl (C) fixed, Oxidation (M) variable, max 1 variable mod, N-terminal Met excision, cross-run transfer on.
  DIA-NN and OpenDIA precursor m/z 400-1200, fragment m/z 200-1800; andes has no m/z range flag.
- Instrument/model: each tool's automatic choice; OpenDIA ThermoTOF on Astral and timsTOF+IM on D8a as in its own
  benchmark; DIA-NN mass accuracy 15 ppm on timsTOF as DIA-NN recommends.
- Earlier per-worker jobs at 4 to 16 CPUs were cancelled and are not used.
- Attempt 1 (11:00-13:10) filled the juan /hps/nobackup fileset: andes finalize, one andes search and three OpenDIA
  arms failed with "Disk quota exceeded". clean96.sh kept logs in /nfs/research/juan/singj/pr654/r96_attempt1 and
  deleted the failed and superseded outputs. Attempt 2 writes to /nfs/research/juan/singj/pr654/r96; DIA-NN and OpenDIA
  arms that finished in attempt 1 stay in $W/r96 and grade96.sbatch reads both roots.
- PXD002952: the andes and OpenDIA .wiff readers both reject its >4 GiB .wiff.scan files (the u32 Idx block offset
  wraps; andes crates/input/src/sciex/wiff.rs check_scan_layout documents the limit), so all three tools read
  vendor-centroided mzML there.
Never rebuild or overwrite a binary that jobs use.
