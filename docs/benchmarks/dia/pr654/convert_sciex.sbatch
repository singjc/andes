#!/bin/bash
#SBATCH -p standard
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 1-00:00:00
# convert_sciex.sbatch DS: prepare one SCIEX set for bench96.sbatch.
#   PXD030304: extract the three HEK cell-line runs (00C3D M04, 00C3T M03, 00C3U M03) from 190614.zip.
#   All sets: write mzML for DIA-NN only, since DIA-NN 2.7.0 on Linux cannot load .wiff ("cannot load the file").
#   andes and OpenDIA read the .wiff natively. ProteoWizard msconvert under wine with the SCIEX vendor reader and
#   vendor centroiding, the recipe used for D10 in the OpenDIA benchmark. Conversion time is logged, not charged to DIA-NN.
#   mzML goes to /nfs/research (the /hps/nobackup fileset filled up); --outfile keeps the run stem, since msconvert
#   otherwise appends the SCIEX sample name.
set -uo pipefail
DS=$1
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/sciex/$DS
P=/nfs/research/juan/singj/opendia/pridebench-20261130
if [ $DS = PXD030304 ]; then
  cd $W && unzip -t -q 190614.zip && unzip -o -q 190614.zip '190614_HEK-QCS_000F2_00C3D_M04_S_1.wiff*' \
    '190614_HEK_008FN_00C3T_M03_S_1.wiff*' '190614_HEK-QCS_000F2_00C3U_M03_S_1.wiff*' || exit 3
  sha256sum $W/*.wiff $W/*.wiff.scan >> $W/SHA256SUMS
fi
O=/nfs/research/juan/singj/pr654/sciex/$DS/mzml; mkdir -p $O
SC=${TMPDIR:-/tmp}/pwiz-$SLURM_JOB_ID; mkdir -p $SC
ALL=($W/*.wiff)
[ -n "${SLURM_ARRAY_TASK_ID:-}" ] && ALL=(${ALL[$SLURM_ARRAY_TASK_ID]})
for f in "${ALL[@]}"; do
  n=$(basename $f .wiff)
  [ -s $O/$n.mzML ] && continue
  /usr/bin/time -f "$n wall_s=%e maxrss_kb=%M" singularity exec --cleanenv --bind $W --bind $O --bind $SC:/scratch $P/sif/pwiz-msconvert.sif bash -c '
    cp -r /wineprefix64 /scratch/wineprefix64 2>/dev/null; export WINEPREFIX=/scratch/wineprefix64 WINEDEBUG=-all HOME=/scratch
    wine msconvert '"$f"' --mzML --zlib --64 --filter "peakPicking vendor msLevel=1-" -o '"$O"' --outfile '"$n.mzML"' ' 2>&1 | tail -3
done
ls -la $O
rm -rf $SC
n_in=${#ALL[@]}; n_out=0; for f in "${ALL[@]}"; do [ -s $O/$(basename $f .wiff).mzML ] && n_out=$((n_out+1)); done
echo "converted $n_out of $n_in"
[ $n_in = $n_out ]
