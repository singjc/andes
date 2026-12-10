# OpenDIA PR654 benchmark index

Engine used for the new runs: OpenDIA `0.1.0-alpha.3` from the codon CI bundle, executed in `ubuntu-24.04.sif` with 16 threads and the same entrapment FASTAs and input selection as the CI benchmark. The runner is `run_opendia_alpha3.sbatch`.

## Existing OpenDIA results

| Source | Scope | Location | Notes |
|---|---|---|---|
| Nov 30 benchmark stack | D1-D8a native and conversion variants | `/nfs/research/juan/singj/opendia/pridebench-20261130/runs/` and `results/EVAL.txt` | Development stack image `opendia-bench-20261130.sif`; indexed in `opendia_nov30.tsv` |
| OpenDIA CI alpha.3 | `diapasef`, `exploris`, `astral`, six runs each | `/nfs/research/juan/singj/opendia/ci-benchmark/runs/0.1.0-alpha.3/` and `results/0.1.0-alpha.3/` | Released engine, OpenMS revision `867bb4a556`; reused, not rerun |
| This benchmark | D1-D7 and D8a | `/nfs/research/juan/singj/opendia/pridebench-20261130/runs/<DS>_od_alpha3/` | Jobs 50841141, 50841390, 50841391, 50841394, 50841395, 50841396, 50841397, 50841398 |

The CI alpha.3 results are the authoritative reusable results for the three matching six-run CI sets. The D1-D7 and D8a jobs extend the same release and execution pattern to the requested OpenDIA benchmark datasets.

## SCIEX input support

The alpha.3 `--help` output identifies `.wiff` as a supported input and selects `SciexTOF` automatically for that suffix. This was checked on codon before the SCIEX worker began its run.

## Reproduction

Submit one dataset with:

```bash
sbatch -J odb-D1-a3 -o /nfs/research/juan/singj/pr654/odb-D1-%j.out \
  run_opendia_alpha3.sbatch D1
```

The script records `inputs.txt`, `metadata.txt`, `hashes.txt`, GNU `time -v` output, and the engine log in the remote run directory. It writes only to the benchmark work directory from the compute node.
