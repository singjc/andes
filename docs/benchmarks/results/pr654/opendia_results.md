# OpenDIA PR654 results

New runs use OpenDIA `0.1.0-alpha.3`, the codon CI container and engine, 16 threads, and the FDRBench entrapment FASTAs selected by the shared CI benchmark runner. Counts and FDP are filled from the evaluator after each run completes.

| Dataset | Runs | Engine | Memory request | Precursors/run | Protein groups/run | Paired precursor FDP | Combined precursor FDP | Wall s | Peak RSS GB | Job |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| D1 | 3 | alpha.3 | 256G | pending | pending | pending | pending | pending | pending | 50841141 |
| D2 | 4 | alpha.3 | 256G | pending | pending | pending | pending | pending | pending | 50842270 |
| D3 | 4 | alpha.3 | 256G | pending | pending | pending | pending | pending | pending | 50842271 |
| D4 | 3 | alpha.3 | 256G | pending | pending | pending | pending | pending | pending | 50842272 |
| D5 | 3 | alpha.3 | 256G | pending | pending | pending | pending | pending | pending | 50842273 |
| D6 | 4 | alpha.3 | 256G | pending | pending | pending | pending | pending | pending | 50842274 |
| D7 | 3 | alpha.3 | 256G | pending | pending | pending | pending | pending | pending | 50842275 |
| D8a | 1 | alpha.3 | 256G | pending | pending | pending | pending | pending | pending | 50842276 |

## Reused alpha.3 CI results

These are existing release results, not reruns in this lane.

| CI set | Runs | Precursors/run | Protein groups/run | Paired precursor FDP | Combined precursor FDP | Wall s | Peak RSS GB |
|---|---:|---:|---:|---:|---:|---:|---:|
| diapasef | 6 | 66,593 | 7,877 | 0.0059 | 0.0063 | 17,201 | 229.4 |
| exploris | 6 | 39,637 | 4,486 | 0.0102 | 0.0107 | 5,362 | 65.7 |
| astral | 6 | 186,514 | 11,448 | 0.0069 | 0.0077 | 7,819 | 60.2 |

The Nov 30 stack remains indexed in `opendia_index.md`; its per-run evaluator rows are in the remote `results/EVAL.txt` and its output directories are under the remote `runs/` tree. The fresh alpha.3 runs are required for D1, D2, D3, D6 and D8a because the Nov 30 native OpenDIA directories for those datasets contain cache artifacts but no evaluator `precursors.tsv`.
