# Foundation benchmark

The wrapper measures wall time and peak RSS for a complete prediction command:

```bash
scripts/bench-foundation.sh -- \
  target/release/andes search ... \
  --predict foundation-rt,foundation-ms2 \
  --predictor-backend ort \
  --predictor-models /path/to/foundation-model
```

Run each artifact with the same peptide/spectrum input, once with `--threads 1` and once with
Andes' default thread setting. Record the wrapper's `Elapsed (wall clock) time` and `Maximum
resident set size` fields. Throughput is `peptide_count / elapsed_seconds` for the prediction
portion. The repository does not currently contain the prior Astral/E. coli input command, so
this recipe is intentionally parameterized rather than reporting fabricated measurements.
