#!/bin/bash
#SBATCH -p standard
#SBATCH -c 96
#SBATCH --mem=400G
#SBATCH --constraint=amd&local_3500g
#SBATCH -t 7-00:00:00
# bench96.sbatch TOOL DS: one tool on one dataset with the shared PR 654 benchmark resources and search space.
#   TOOL: andes (PR 654, 43f29f52) | andes-msN (the same with --dia-mobility-slices N, diaPASEF sets only)
#         | diann (2.7.0 Academia) | opendia (0.1.0-alpha.3)
#   DS: D1..D7, D8a, CI-diapasef, CI-exploris, CI-astral, SCIEX PXD015912, PXD002952, PXD030304 (convert_sciex.sbatch first;
#   DIA-NN reads the vendor-centroided mzML because its Linux build cannot load .wiff, andes and OpenDIA read the .wiff;
#   on PXD002952 every tool reads the mzML, since the andes and OpenDIA .wiff readers both reject its 6.6-7.1 GB
#   .wiff.scan files: "scan N starts at block offset ... before the previous scan's offset 4294797924", a 32-bit wrap)
# Outputs go to /nfs/research (the /hps/nobackup fileset filled up during the first attempt, see clean96.sh).
# Resources, identical for every tool: 96 CPUs and 96 threads in every step, 400 GB, the 128-CPU AMD EPYC 9555 nodes
# (feature local_3500g), the whole job under GNU time -v (wall, peak RSS, user+sys CPU; CPU efficiency =
# (user + sys) / (wall x 96)). OpenDIA also gets -memory_limit 400 so its automatic parallel runs use the same budget.
# Search space, identical where the tool exposes it: the dataset's FDRBench protein-level entrapment FASTA (r = 1),
# trypsin cleaving after K/R also before P (andes trypsin, DIA-NN K*,R*, OpenDIA Trypsin/P), 1 missed cleavage,
# length 7-30, charge 2-4, Carbamidomethyl (C) fixed, Oxidation (M) variable, at most 1 variable modification,
# protein N-terminal Met excision (andes default, DIA-NN --met-excision), cross-run transfer on (andes finalize,
# DIA-NN --reanalyse, OpenDIA cross-run pass default). DIA-NN and OpenDIA precursor m/z 400-1200 and fragment m/z
# 200-1800 (OpenDIA defaults; andes has no m/z range flag and searches the isolation windows). Every tool starts from
# the FASTA: DIA-NN and OpenDIA build a predicted library, andes searches the FASTA with predicted RT and MS2 features.
# Instrument handling is each tool's automatic choice, except OpenDIA's ThermoTOF / timsTOF-IM flags that its own
# benchmark sets for Astral and the D8a run, and DIA-NN's own advice to fix MS1/MS2 mass accuracy at 15 ppm on timsTOF.
# Each tool reports at its own run-level and global 1% FDR; DIA-NN writes up to 5% and the grader cuts at 1%.
set -uo pipefail
TOOL=$1; DS=$2
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench
P=/nfs/research/juan/singj/opendia/pridebench-20261130; C=/nfs/research/juan/singj/opendia; CI=$C/ci-benchmark
XR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-12_02_run_experiment-runner
T=96
case $DS in
  D1) FA=$P/fasta/hye_fdrbench.fasta; IN=($P/data/D1/*.d) ;;
  D2) FA=$P/fasta/hye_fdrbench.fasta; IN=($P/data/D2/*.raw) ;;
  D3) FA=$P/fasta/hye_fdrbench.fasta; IN=($P/data/D3/*.raw) ;;
  D4) FA=$P/fasta/human_fdrbench.fasta; IN=($P/data/D4/*.raw) ;;
  D5) FA=$P/fasta/mouse_fdrbench.fasta; IN=($P/data/D5/*.raw) ;;
  D6) FA=$P/fasta/hye_fdrbench.fasta
      IN=($(for z in 200SPD_DIA_075ng_Final 200SPD_DIA_1_5ng 200SPD_DIA_3ng 200SPD_DIA_15ng; do ls -d $P/data/D6/$z/*.d | sort | head -1; done)) ;;
  D7) FA=$P/fasta/he_fdrbench.fasta; IN=($P/data/D7/*.raw) ;;
  D6h) FA=$P/fasta/hye_fdrbench.fasta
      IN=($(for z in 200SPD_DIA_075ng_Final 200SPD_DIA_1_5ng 200SPD_DIA_3ng 200SPD_DIA_15ng; do ls -d $P/data/D6/$z/*.d | sort | sed -n 2p; done)) ;;
  D9) FA=$P/fasta/he_fdrbench.fasta
      IN=($P/data/D9/20220407_KK_HeLa_Ecoli-20perc_1ng_R1_D1_1_6869.d $P/data/D9/20220407_KK_HeLa_Ecoli-20perc_10ng_R1_G4_1_6896.d $P/data/D9/20220407_KK_HeLa_Ecoli-20perc_100ng_R1_G7_1_6922.d) ;;
  D8a) FA=$P/fasta/human_fdrbench.fasta; IN=($C/evshare-20261126/data/20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d) ;;
  CI-diapasef) FA=$CI/fasta/hye_fdrbench.fasta; IN=($CI/data/diapasef/*.d) ;;
  CI-exploris) FA=$CI/fasta/hye_fdrbench.fasta; IN=($CI/data/exploris/*.raw) ;;
  CI-astral) FA=$CI/fasta/hye_fdrbench.fasta; IN=($CI/data/astral/*.raw) ;;
  PXD015912) FA=$P/fasta/hye_fdrbench.fasta; IN=($W/sciex/PXD015912/*.wiff) ;;
  PXD002952) FA=$P/fasta/hye_fdrbench.fasta; IN=(/nfs/research/juan/singj/pr654/sciex/PXD002952/mzml/*.mzML) ;;
  PXD030304) FA=$P/fasta/human_fdrbench.fasta; IN=($W/sciex/PXD030304/*.wiff) ;;
  *) echo "bad dataset $DS"; exit 2 ;;
esac
for f in "${IN[@]}"; do [ -e "$f" ] || { echo "missing input $f"; exit 2; }; done
R=/nfs/research/juan/singj/pr654/r96
O=$R/$TOOL/$DS
SC=${TMPDIR:-/tmp}/b96-$SLURM_JOB_ID; mkdir -p $SC
B=$XR/bin/pr654/andes
test ! -e $O || { echo "exists $O"; exit 1; }
mkdir -p $O
CPU=$(lscpu | awk -F: '/Model name/{gsub(/^ +/,"",$2); print $2; exit}')
printf 'tool=%s\ndataset=%s\njob=%s\nnode=%s\ncpu=%s\ncpus=%s\nmem=%s\nthreads=%s\nruns=%s\nfasta=%s\n' $TOOL $DS \
  $SLURM_JOB_ID "$(hostname)" "$CPU" ${SLURM_CPUS_PER_TASK:-} ${SLURM_MEM_PER_NODE:-} $T ${#IN[@]} $FA > $O/metadata.txt
printf '%s\n' "${IN[@]}" > $O/inputs.txt
echo "tool $TOOL dataset $DS runs ${#IN[@]} node $(hostname) cpu $CPU"
MS=(); case $TOOL in andes-ms*) MS=(--dia-mobility-slices ${TOOL#andes-ms}) ;; esac
case $TOOL in
andes|andes-ms*)
  [ "$(cat $XR/bin/pr654/COMMIT)" = 43f29f529398800b01c10d3dc24ddd2255a18946 ] || { echo "wrong andes binary"; exit 1; }
  sha256sum $B $FA > $O/hashes.txt
  export DOTNET_ROOT=/homes/pst_prd/.dotnet DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
  SPACE=(--enzyme trypsin --max-missed-cleavages 1 --min-length 7 --max-length 30 --charge 2..4
         --fixed-mods "Carbamidomethyl (C)" --variable-mods "Oxidation (M)" --max-mods 1)
  cat > $SC/andes_job.sh <<EOF
set -e
cd $O
EOF
  for f in "${IN[@]}"; do
    r=$(basename "$f"); r=${r%.raw}; r=${r%.d}; r=${r%.wiff}; r=${r%.mzML}
    printf '%q ' $B --spectrum "$f" --database $FA "${SPACE[@]}" --dia "${MS[@]}" --predict rt,ms2 --rescore --threads $T \
      --quant-dir $O/q --output-pin $O/$r.pin >> $SC/andes_job.sh; echo "> $O/$r.search.log 2>&1" >> $SC/andes_job.sh
  done
  for f in "${IN[@]}"; do
    r=$(basename "$f"); r=${r%.raw}; r=${r%.d}; r=${r%.wiff}; r=${r%.mzML}
    printf '%q ' $B quant extract --quant-dir $O/q --run "$r" --threads $T >> $SC/andes_job.sh; echo "> $O/$r.extract.log 2>&1" >> $SC/andes_job.sh
  done
  printf '%q ' $B quant finalize --quant-dir $O/q -o $O/study --database $FA --enzyme trypsin \
    --fixed-mods "Carbamidomethyl (C)" --variable-mods "Oxidation (M)" --seed 42 --threads $T >> $SC/andes_job.sh
  echo "> $O/finalize.log 2>&1" >> $SC/andes_job.sh
  cp $SC/andes_job.sh $O/andes_job.sh
  /usr/bin/time -v -o $O.time bash $SC/andes_job.sh
  rc=$? ;;
diann)
  D=/nfs/research/juan/singj/pr654/diann-2.7.0; SIF=$P/sif/diann-2.2.0-dotnetsdk.sif
  sha256sum $D/diann-linux $SIF $FA > $O/hashes.txt
  F=(); for f in "${IN[@]}"; do
    case $f in *.wiff) f=$(dirname $f)/mzml/$(basename $f .wiff).mzML; [ -s $f ] || { echo "missing $f"; exit 2; } ;; esac
    F+=(--f "$f"); done
  case $DS in D1|D6|D6h|D9|D8a|CI-diapasef) F+=(--mass-acc 15 --mass-acc-ms1 15) ;; esac
  /usr/bin/time -v -o $O.time singularity exec --cleanenv --no-home --home $SC:/tmp --env TMPDIR=/tmp \
    --bind $C --bind $W --bind $R/.. --bind $D:/opt/diann $SIF /opt/diann/diann-linux "${F[@]}" --fasta $FA --fasta-search \
    --predictor --gen-spec-lib --out-lib $O/library.parquet --out $O/report.parquet --temp /tmp --threads $T --verbose 1 \
    --qvalue 0.05 --matrices --reanalyse --cut 'K*,R*' --missed-cleavages 1 --min-pep-len 7 --max-pep-len 30 \
    --min-pr-charge 2 --max-pr-charge 4 --min-pr-mz 400 --max-pr-mz 1200 --min-fr-mz 200 --max-fr-mz 1800 \
    --met-excision --unimod4 --var-mods 1 --var-mod UniMod:35,15.994915,M > $O/diann.log 2>&1
  rc=$?
  { grep -q "cannot read" $O/diann.log || [ ! -s $O/report.parquet ]; } && rc=9 ;;
opendia)
  E=$CI/engines/0.1.0-alpha.3/opendia-engine-0.1.0-alpha.3-linux-x64
  sha256sum $E/OpenDIA $CI/sif/ubuntu-24.04.sif $FA > $O/hashes.txt
  X=(); case $DS in D4|D5|D7|CI-astral) X=(-fasta_library:instrument ThermoTOF) ;; D8a) X=(-fasta_library:instrument timsTOF -fasta_library:library_im on) ;; esac
  /usr/bin/time -v -o $O.time singularity exec --cleanenv --no-home --home $SC:/tmp --env TMPDIR=/tmp --bind $C --bind $W --bind $R/.. \
    --bind $SC:/tmp $CI/sif/ubuntu-24.04.sif $E/OpenDIA -in "${IN[@]}" -fasta $FA "${X[@]}" \
    -fasta_library:library_cache $O/cache -out_dir $O -threads $T -memory_limit 400 \
    -extraction:spectrum_cache_dir /tmp > $O.log 2>&1
  rc=$?
  [ -s $O/precursors.tsv ] || rc=9 ;;
*) echo "bad tool $TOOL"; exit 2 ;;
esac
rm -rf $SC
W_S=$(grep Elapsed $O.time | awk '{print $NF}'); RSS=$(grep "Maximum resident" $O.time | awk '{print $NF}')
U=$(grep "User time" $O.time | awk '{print $NF}'); S=$(grep "System time" $O.time | awk '{print $NF}')
echo "$TOOL $DS exit=$rc wall=$W_S maxrss_kb=$RSS user_s=$U sys_s=$S" | tee $O/summary.txt
exit $rc
