#!/usr/bin/env bash
#SBATCH --partition=standard
#SBATCH --time=72:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=400G
#SBATCH --output=/nfs/research/juan/singj/pr654/andes-D1-retry-%j.out
#SBATCH --error=/nfs/research/juan/singj/pr654/andes-D1-retry-%j.err
set -euo pipefail
W=/nfs/research/juan/singj/opendia/pridebench-20261130
BASE=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench
XR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-12_02_run_experiment-runner
B=$XR/bin/pr654/andes
Q=$BASE/andes/D1_retry
F=$W/fasta/hye_fdrbench.fasta
mkdir -p "$Q" "$Q/logs"
mapfile -t IN < <(find "$W/data/D1" -mindepth 1 -maxdepth 1 -type d -name '*.d' | sort)
printf 'job=%s node=%s cpu=%s binary=%s\n' "$SLURM_JOB_ID" "$(hostname)" "$(lscpu | awk -F: '/Model name/{print $2; exit}')" "$(sha256sum "$B" | cut -d' ' -f1)" | tee "$Q/meta.txt"
printf '%s\n' "${IN[@]}" > "$Q/inputs.txt"
for s in "${IN[@]}"; do
  r=$(basename "$s")
  /usr/bin/time -v -o "$Q/logs/$r.time" "$B" --spectrum "$s" --database "$F" --dia --predictor-instrument timsTOF --predict rt,ms2 --rescore --quant-dir "$Q" --output-pin "$Q/$r.pin" --threads 4 --enzyme trypsin --max-missed-cleavages 1 --min-length 7 --max-length 30 --charge 2..4 --fixed-mods 'Carbamidomethyl (C)' --variable-mods 'Oxidation (M)' --max-mods 1 > "$Q/logs/$r.log" 2>&1
done
for s in "${IN[@]}"; do "$B" quant extract --quant-dir "$Q" --run "$(basename "$s")"; done
"$B" quant finalize --quant-dir "$Q" -o "$Q/D1" --database "$F" --seed 42 --enzyme trypsin --max-missed-cleavages 1 --min-length 7 --max-length 30 --charge 2..4 --fixed-mods 'Carbamidomethyl (C)' --variable-mods 'Oxidation (M)' --max-mods 1
