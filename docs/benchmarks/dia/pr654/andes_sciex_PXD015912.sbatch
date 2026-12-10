#!/usr/bin/env bash
#SBATCH --cpus-per-task=16
#SBATCH --mem=400G
#SBATCH --time=72:00:00
#SBATCH --output=/nfs/research/juan/singj/pr654/andes-sciex-%j.out
#SBATCH --error=/nfs/research/juan/singj/pr654/andes-sciex-%j.err
set -euo pipefail
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench
P=/nfs/research/juan/singj/opendia/pridebench-20261130
XR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-12_02_run_experiment-runner
B=$XR/bin/pr654/andes
Q=$W/andes/PXD015912
F=$P/fasta/hye_fdrbench.fasta
D=$W/sciex/PXD015912
mkdir -p "$Q/logs"
mapfile -t IN < <(find "$D" -maxdepth 1 -type f -name '*.wiff' | sort)
printf '%s\n' "${IN[@]}" > "$Q/inputs.txt"
printf 'job=%s node=%s cpu=%s binary=%s\n' "$SLURM_JOB_ID" "$(hostname)" "$(lscpu | awk -F: '/Model name/{print $2; exit}')" "$(sha256sum "$B" | cut -c1-12)" > "$Q/meta.txt"
for s in "${IN[@]}"; do r=$(basename "$s" .wiff); /usr/bin/time -v -o "$Q/logs/$r.time" "$B" --spectrum "$s" --database "$F" --dia --predictor-instrument SciexTOF --predict rt,ms2 --rescore --quant-dir "$Q" --output-pin "$Q/$r.pin" --threads 16 --enzyme trypsin --max-missed-cleavages 1 --min-length 7 --max-length 30 --charge 2..4 --fixed-mods 'Carbamidomethyl (C)' --variable-mods 'Oxidation (M)' --max-mods 1 > "$Q/logs/$r.log" 2>&1; done
for s in "${IN[@]}"; do "$B" quant extract --quant-dir "$Q" --run "$(basename "$s" .wiff)"; done
"$B" quant finalize --quant-dir "$Q" -o "$Q/PXD015912" --database "$F" --seed 42 --enzyme trypsin --max-missed-cleavages 1 --min-length 7 --max-length 30 --charge 2..4 --fixed-mods 'Carbamidomethyl (C)' --variable-mods 'Oxidation (M)' --max-mods 1
