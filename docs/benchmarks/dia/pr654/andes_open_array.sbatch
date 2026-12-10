#!/usr/bin/env bash
#SBATCH --job-name=andes-pr654-open
#SBATCH --array=0-9%10
#SBATCH --partition=standard
#SBATCH --time=7-00:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=400G
#SBATCH --output=/nfs/research/juan/singj/pr654/andes-open-%A_%a.out
#SBATCH --error=/nfs/research/juan/singj/pr654/andes-open-%A_%a.err
set -euo pipefail
W=/nfs/research/juan/opendia/pridebench-20261130
P=/nfs/research/juan/singj/opendia/pridebench-20261130
C=/nfs/research/juan/singj/opendia
CI=$C/ci-benchmark
BASE=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench
XR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-12_02_run_experiment-runner
B=$XR/bin/pr654/andes
case "$SLURM_ARRAY_TASK_ID" in
0) DS=D2; DB=hye; MODEL=QE; mapfile -t IN < <(find "$P/data/D2" -maxdepth 1 -type f -name '*.raw' | sort) ;;
1) DS=D3; DB=hye; MODEL=QE; mapfile -t IN < <(find "$P/data/D3" -maxdepth 1 -type f -name '*.raw' | sort) ;;
2) DS=D4; DB=human; MODEL=Lumos; mapfile -t IN < <(find "$P/data/D4" -maxdepth 1 -type f -name '*.raw' | sort) ;;
3) DS=D5; DB=mouse; MODEL=Lumos; mapfile -t IN < <(find "$P/data/D5" -maxdepth 1 -type f -name '*.raw' | sort) ;;
4) DS=D6; DB=hye; MODEL=timsTOF; mapfile -t IN < <(for z in 200SPD_DIA_075ng_Final 200SPD_DIA_1_5ng 200SPD_DIA_3ng 200SPD_DIA_15ng; do find "$P/data/D6/$z" -maxdepth 1 -type f -name '*.d' | sort | head -1; done) ;;
5) DS=D7; DB=he; MODEL=Lumos; mapfile -t IN < <(find "$P/data/D7" -maxdepth 1 -type f -name '*.raw' | sort) ;;
6) DS=D8a; DB=human; MODEL=timsTOF; IN=("$C/evshare-20261126/data/20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d") ;;
7) DS=CI-diapasef; DB=hye; MODEL=timsTOF; mapfile -t IN < <(find "$CI/data/diapasef" -maxdepth 1 -type d -name '*.d' | sort) ;;
8) DS=CI-exploris; DB=hye; MODEL=QE; mapfile -t IN < <(find "$CI/data/exploris" -maxdepth 1 -type f -name '*.raw' | sort) ;;
9) DS=CI-astral; DB=hye; MODEL=Lumos; mapfile -t IN < <(find "$CI/data/astral" -maxdepth 1 -type f -name '*.raw' | sort) ;;
esac
if [[ "$DS" == CI-* ]]; then
  F=$CI/fasta/hye_fdrbench.fasta
else
  case "$DB" in hye) F=$P/fasta/hye_fdrbench.fasta;; human) F=$P/fasta/human_fdrbench.fasta;; mouse) F=$P/fasta/mouse_fdrbench.fasta;; he) F=$P/fasta/he_fdrbench.fasta;; esac
fi
Q=$BASE/andes/$DS; mkdir -p "$Q/logs"
printf 'job=%s dataset=%s node=%s cpu=%s binary=%s\n' "$SLURM_JOB_ID" "$DS" "$(hostname)" "$(lscpu | awk -F: '/Model name/{print $2; exit}')" "$(sha256sum "$B" | cut -d' ' -f1)" | tee "$Q/meta.txt"
printf '%s\n' "${IN[@]}" > "$Q/inputs.txt"
for s in "${IN[@]}"; do r=$(basename "$s"); /usr/bin/time -v -o "$Q/logs/$r.time" "$B" --spectrum "$s" --database "$F" --dia --predictor-instrument "$MODEL" --predict rt,ms2 --rescore --quant-dir "$Q" --output-pin "$Q/$r.pin" --threads 16 --enzyme trypsin --max-missed-cleavages 1 --min-length 7 --max-length 30 --charge 2..4 --fixed-mods 'Carbamidomethyl (C)' --variable-mods 'Oxidation (M)' --max-mods 1 > "$Q/logs/$r.log" 2>&1; done
for s in "${IN[@]}"; do "$B" quant extract --quant-dir "$Q" --run "$(basename "$s")"; done
"$B" quant finalize --quant-dir "$Q" -o "$Q/$DS" --database "$F" --seed 42 --enzyme trypsin --max-missed-cleavages 1 --min-length 7 --max-length 30 --charge 2..4 --fixed-mods 'Carbamidomethyl (C)' --variable-mods 'Oxidation (M)' --max-mods 1
