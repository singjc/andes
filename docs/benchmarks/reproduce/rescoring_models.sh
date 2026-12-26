#!/bin/bash
#SBATCH -p standard -c 8 --mem=48G -t 4:00:00 -J rescoring_models
# Rescoring-model benchmark (results/rescoring_models.json): an andes build without
# --rescore-model (src_main.tgz) against one with it (src_branch.tgz), each model at seeds 42, 1
# and 2. D holds data/ (the spectra and FASTA named below); H holds the two source archives,
# entrapment_fdp.py, entrap_common.py and the results. Builds and runs in node-local $TMPDIR.
# astral_pep needs data/hye_pepshuffle.fasta from build_shuffled_entrap.py hye.fasta --seed 1.
#   D=<data> H=<work> sbatch rescoring_models.sh     # DATASETS="astral" SEEDS="42" to narrow
set -uo pipefail
D=${D:?data directory} H=${H:?work directory}
W=${TMPDIR:-/tmp}/redeem_bench_${SLURM_JOB_ID:-local}
mkdir -p $W $H/results
export CARGO_HOME=$W/cargo
PY=${PY:-python3}
log(){ echo "$*" | tee -a $H/RESULTS.txt; }
log "== $(date -u +%FT%TZ) $(hostname) nproc=$(nproc) job=${SLURM_JOB_ID:-local} cpu=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | xargs)"

build(){ local tag=$1; mkdir -p $W/src_$tag; tar xzf $H/src_$tag.tgz -C $W/src_$tag
  (cd $W/src_$tag && log "$tag rustc: $(rustc -V)" && CARGO_TARGET_DIR=$W/target_$tag cargo build --release --locked -p andes > $H/build_$tag.log 2>&1) \
    || { log "BUILD_FAILED $tag"; tail -20 $H/build_$tag.log; exit 1; }
  log "$tag build: $(tail -1 $H/build_$tag.log | xargs)"; }
build main; build branch
MAIN=$W/target_main/release/andes; BR=$W/target_branch/release/andes

tm(){ local f=$1; echo "wall=$(grep 'Elapsed (wall' $f | awk '{print $NF}') cpu_s=$(awk '/User time|System time/{s+=$NF} END{printf "%.0f", s}' $f) rss_gb=$(grep 'Maximum resident' $f | awk '{printf "%.2f", $NF/1048576}')"; }
arm(){ local tag=$1 bin=$2 ds=$3 te=$4 rep=$5; shift 5
  local o=$W/out/$tag/$ds/$rep; mkdir -p $o
  /usr/bin/time -v $bin "$@" --threads 8 --rescore --output-pin $o/$ds.pin --output-tsv $o/$ds.tsv > $o/stdout 2> $o/err
  local rc=$? p; p=$(ls $o/*.percolator.target.psms.txt 2>/dev/null | head -1)
  local r=$H/results/$tag/$ds/$rep; mkdir -p $r; cp $o/err $r/; grep -h 'PHASE\|backend\|rescor' $o/err > $r/phases.txt
  if [ $rc -ne 0 ] || [ -z "$p" ]; then log "$ds $tag $rep FAILED rc=$rc"; tail -5 $o/err; return; fi
  gzip -c $p > $r/target.psms.txt.gz
  log "$ds $tag $rep psms_md5=$(md5sum < $p | cut -c1-10) q01_md5=$(md5sum < $o/$ds.q0p01.tsv | cut -c1-10) rescore_s=$(grep -o "target PSMs \[[0-9.]*s\]" $o/err | tail -1 | tr -dc "0-9.") $(tm $o/err) | $($PY $H/entrapment_fdp.py $p $te $fa)"
  rm -f $o/$ds.pin; }
ds_args(){ case $1 in
  tmt) te=-1 fa=; A=(--spectrum $D/data/a05058.mzML --database $D/data/tmt_db.fasta --fixed-mods "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)" --variable-mods "Oxidation (M)");;
  ups1) te=2.451 fa=$D/data/yeast_entrap.fasta; A=(--spectrum $D/data/UPS1_5000amol_R1.mzML --database $D/data/yeast_entrap.fasta);;
  astral) te=0.900 fa=$D/data/hye_entrap.fasta; A=(--spectrum $D/data/astral.mzML --database $D/data/hye_entrap.fasta --precursor-tol 10ppm --enzyme trypsin);;
  astral_pep) te=1.057 fa=$D/data/hye_pepshuffle.fasta; A=(--spectrum $D/data/astral.mzML --database $fa --precursor-tol 10ppm --enzyme trypsin);;
esac; }
for ds in ${DATASETS:-tmt ups1 astral astral_pep}; do
  ds_args $ds
  arm main $MAIN $ds $te s42 "${A[@]}"
  arm default $BR $ds $te s42 "${A[@]}"
  for sd in ${SEEDS:-42 1 2}; do
    arm percolator $BR $ds $te s$sd "${A[@]}" --rescore-seed $sd
    for m in svm lda gbdt mlp; do arm $m $BR $ds $te s$sd "${A[@]}" --rescore-model $m --rescore-seed $sd; done
  done
done
rm -rf $W
log BENCH_DONE
