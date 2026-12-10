#!/bin/bash
#SBATCH -c 16
#SBATCH --mem=256G
#SBATCH -t 72:00:00
set -uo pipefail
W=/nfs/research/juan/singj/opendia/pridebench-20261130
C=/nfs/research/juan/singj/opendia
CI=/nfs/research/juan/singj/opendia/ci-benchmark
DS=$1
case "$DS" in
  D1|D2|D3|D6) DB=hye ;;
  D4|D8a) DB=human ;;
  D5) DB=mouse ;;
  D7) DB=he ;;
  *) echo "bad dataset $DS" >&2; exit 2 ;;
esac
FASTA=$W/fasta/${DB}_fdrbench.fasta
case "$DS" in
  D1) IN=($(find "$W/data/D1" -mindepth 1 -maxdepth 1 -type d -name '*.d' | sort)) ;;
  D6) IN=($(for z in 200SPD_DIA_075ng_Final 200SPD_DIA_1_5ng 200SPD_DIA_3ng 200SPD_DIA_15ng; do find "$W/data/D6/$z" -mindepth 1 -maxdepth 1 -type d -name '*.d' | sort | head -1; done)) ;;
  D8a) IN=("$C/evshare-20261126/data/20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d") ;;
  *) IN=($(find "$W/data/$DS" -mindepth 1 -maxdepth 1 -type f -name '*.raw' | sort)) ;;
esac
[ ${#IN[@]} -ge 1 ] || { echo "no inputs for $DS" >&2; exit 2; }
O=$W/runs/${DS}_od_alpha3
[ ! -e "$O" ] || { echo "exists $O" >&2; exit 1; }
mkdir -p "$O"
printf '%s\n' "${IN[@]}" > "$O/inputs.txt"
printf 'dataset=%s\nengine=0.1.0-alpha.3\nthreads=%s\nnode=%s\ncpu=%s\n' "$DS" "${SLURM_CPUS_PER_TASK:-16}" "$(hostname)" "$(lscpu | awk -F: '/Model name/{gsub(/^ +/,"",$2); print $2; exit}')" > "$O/metadata.txt"
sha256sum "$FASTA" "$CI/engines/0.1.0-alpha.3/opendia-engine-0.1.0-alpha.3-linux-x64/OpenDIA" "$CI/sif/ubuntu-24.04.sif" > "$O/hashes.txt"
SC=${TMPDIR:-/tmp}/opendia-$SLURM_JOB_ID; mkdir -p "$SC"
X=(); case "$DS" in D4|D5|D7) X=(-fasta_library:instrument ThermoTOF) ;; D8a) X=(-fasta_library:instrument timsTOF -fasta_library:library_im on) ;; esac
E="$CI/engines/0.1.0-alpha.3/opendia-engine-0.1.0-alpha.3-linux-x64"
RUN=(singularity exec --cleanenv --no-home --home "$SC:/tmp" --env TMPDIR=/tmp --bind "$C" --bind "$SC:/tmp" "$CI/sif/ubuntu-24.04.sif" "$E/OpenDIA")
/usr/bin/time -v -o "$O.time" "${RUN[@]}" -in "${IN[@]}" -fasta "$FASTA" "${X[@]}" -out_dir "$O" -threads 16 > "$O.log" 2>&1
rc=$?
rm -rf "$SC"
echo "$DS exit=$rc"
exit "$rc"
