#!/bin/bash
#SBATCH -p standard
#SBATCH -c 96
#SBATCH --mem=400G
#SBATCH --constraint=amd&local_3500g
#SBATCH -t 7-00:00:00
# bench96main.sbatch TOOL DS LABEL COMMIT: one andes build on one dataset, with the PR 654 benchmark
# resources and search space of bench96.sbatch, so a new build's row is comparable with the rows
# already in r96/eval.
#   TOOL: output name under r96, "<name>-ms<N>", "<name>-ms<N>-im" or either with a -fim or
#         a -p<PPM>, -n<N>, -k<N>, -m<K>, -q<K>, -r<PCT> or -s<SEED> suffix. -s<SEED> sets both the andes decoy
#         seed and the quant finalize seed, so a seed replicate of any arm is "<arm>-s<SEED>".
#         -p<PPM> suffix. ms<N> sets --dia-mobility-slices N; the -im suffix adds im to --predict
#         (diaPASEF ion mobility, needs pass 2, so --predict stays rt,ms2[,im]); the -fim suffix
#         adds --dia-fragment-mobility, which keeps the 1/K0 of each fragment peak; the -p<PPM>
#         suffix sets --dia-ms1-tol-ppm PPM (the MS1 gate, default 5, which the option's own help
#         says is too tight for timsTOF MS1); the -n<N> suffix sets --top-n N, which in DIA also
#         raises the re-rank pool the fragment index keeps per spectrum (default 100); the -k<N>
#         suffix sets --fragment-index-top-k N, the candidates the fragment-ion index returns per
#         spectrum (default 100), which also raises the DIA re-rank pool to N; the -r<PCT> suffix
#         sets --fragment-index-vote-ratio PCT/100, which lets retrieval go deeper in a crowded
#         spectrum than in a sparse one; the -m<K> suffix sets --dia-frame-merge K, which pools
#         every K consecutive frames of a diaPASEF window into one spectrum; the -q<K> suffix sets
#         --dia-keep-per-peptide, which keeps each peptidoform's best PIN row on top of the per-scan
#         cut (the flag is a switch, so -q1 turns it on and -q0 leaves it off, and the names of the
#         earlier arms still read the same way); the -v<K> suffix sets --dia-vote-length-norm, which
#         ranks the vote cut by a candidate's matched share of its own possible ions rather than by
#         the raw matched count (-v1 on, -v0 off); the -g<MIL> suffix sets --dia-pred-mobility-margin MIL/1000 (Vs/cm2), the
#         diaPASEF mobility gate of the vote cut, so -g50 is a 0.050 margin around the scan's
#         mobility slice; the -w<MILLI> suffix sets --dia-rt-penalty-weight MILLI/1000, the weight of
#         the squared RT z-score in the vote cut and the per-scan cut (default 0.5), so -w0 ranks
#         both cuts by their evidence alone; the -x<TTH> suffix sets --dia-mobility-slice-width
#         TTH/10000 (1/K0), so -x1496 asks for slices of 0.1496 1/K0 and each window takes the count
#         its own mobility span needs, which replaces the one count of ms<N>. A -m<K>, -q<K>, -g<MIL>,
#         -w<MILLI> or -x<TTH> suffix is written before -k<N>, as in "pkeep-ms8-q1-k300", because the
#         suffixes are stripped from the end, and -x<TTH> is written before -v<K>, -q<K> and -k<N>,
#         as in "pkeep-ms1-x831-q1-k300".
#   DS:   D1, D6, D8a, CI-diapasef (the diaPASEF sets; the other sets of bench96.sbatch work too).
#         D9 and D6h are the untuned diaPASEF holdouts (2027-01-01): D9 is a HeLa/E. coli set from another
#         lab (one 20 % E. coli run at 1, 10 and 100 ng), D6h is the second run of each D6 dilution.
#   LABEL, COMMIT: build slot under $XR/bin/<LABEL> and the commit its COMMIT file must hold.
# Everything else is bench96.sbatch's andes arm unchanged: 96 CPUs and 96 threads in every step,
# 400 GB, the AMD EPYC 9555 nodes, the dataset's FDRBench entrapment FASTA, trypsin with 1 missed
# cleavage, length 7-30, charge 2-4, Carbamidomethyl (C) fixed, Oxidation (M) variable, at most 1
# variable modification, per-run search then quant extract per run then one quant finalize at seed
# 42, the whole job under GNU time -v.
set -uo pipefail
TOOL=$1; DS=$2; LABEL=$3; COMMIT=$4
P=/nfs/research/juan/singj/opendia/pridebench-20261130; C=/nfs/research/juan/singj/opendia; CI=$C/ci-benchmark
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench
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
case $TOOL in
  *-s[0-9]*) SEEDN=${TOOL##*-s}; TOOL_S=${TOOL%-s*} ;;
  *) SEEDN=42; TOOL_S=$TOOL ;;
esac
case $SEEDN in ''|*[!0-9]*) echo "bad seed in $TOOL"; exit 2 ;; esac
case $TOOL_S in
  *-r[0-9]*) RPCT=${TOOL_S##*-r}; RATIO=(--fragment-index-vote-ratio "0.$RPCT"); TOOL_R=${TOOL_S%-r*} ;;
  *) RPCT=0; RATIO=(); TOOL_R=$TOOL_S ;;
esac
case $RPCT in ''|*[!0-9]*) echo "bad vote ratio in $TOOL"; exit 2 ;; esac
case $TOOL_R in
  *-k[0-9]*) TOPK=${TOOL_R##*-k}; IDXK=(--fragment-index-top-k $TOPK); TOOL_K=${TOOL_R%-k*} ;;
  *) TOPK=0; IDXK=(); TOOL_K=$TOOL_R ;;
esac
case $TOPK in ''|*[!0-9]*) echo "bad index top-k in $TOOL"; exit 2 ;; esac
case $TOOL_K in
  *-m[0-9]*) MERGE=${TOOL_K##*-m}; FMERGE=(--dia-frame-merge $MERGE); TOOL_M=${TOOL_K%-m*} ;;
  *) MERGE=1; FMERGE=(); TOOL_M=$TOOL_K ;;
esac
case $MERGE in ''|*[!0-9]*) echo "bad frame merge in $TOOL"; exit 2 ;; esac
case $TOOL_M in
  *-q[0-9]*) PKEEP=${TOOL_M##*-q}; TOOL_Q=${TOOL_M%-q*}
             # The flag is a switch now: -q1 keeps each peptidoform's best row, -q0 keeps the
             # per-scan cut alone, so the arm names of the earlier runs still read the same way.
             if [ "$PKEEP" -gt 0 ]; then KEEPP=(--dia-keep-per-peptide); else KEEPP=(); fi ;;
  *) PKEEP=0; KEEPP=(); TOOL_Q=$TOOL_M ;;
esac
case $PKEEP in ''|*[!0-9]*) echo "bad peptide keep in $TOOL"; exit 2 ;; esac
case $TOOL_Q in
  *-v[0-9]*) VNORM=${TOOL_Q##*-v}; TOOL_V=${TOOL_Q%-v*}
             # -v1 ranks the vote cut by a candidate's matched share of its own possible ions
             # instead of by the raw matched count, which a short peptide cannot win.
             if [ "$VNORM" -gt 0 ]; then VLN=(--dia-vote-length-norm); else VLN=(); fi ;;
  *) VNORM=0; VLN=(); TOOL_V=$TOOL_Q ;;
esac
case $VNORM in ''|*[!0-9]*) echo "bad vote length norm in $TOOL"; exit 2 ;; esac
case $TOOL_V in
  *-x[0-9]*) XTTH=${TOOL_V##*-x}; TOOL_X=${TOOL_V%-x*}
             # -x<TTH> sets --dia-mobility-slice-width TTH/10000 (1/K0), so each window takes the
             # slice count its own mobility span needs instead of the one count of ms<N>. The
             # windows of one run span 0.1875 to 0.5840 1/K0, so a count cannot hold a width.
             SWID=(--dia-mobility-slice-width "$(awk -v m="$XTTH" 'BEGIN{printf "%.4f", m/10000}')") ;;
  *) XTTH=0; SWID=(); TOOL_X=$TOOL_V ;;
esac
case $XTTH in ''|*[!0-9]*) echo "bad mobility slice width in $TOOL"; exit 2 ;; esac
case $TOOL_X in
  *-g[0-9]*) GMIL=${TOOL_X##*-g}; TOOL_G=${TOOL_X%-g*} ;;
  *) GMIL=0; TOOL_G=$TOOL_X ;;
esac
case $GMIL in ''|*[!0-9]*) echo "bad mobility margin in $TOOL"; exit 2 ;; esac
if [ "$GMIL" -gt 0 ]; then
  PREDIM=(--dia-pred-mobility-margin "$(awk -v m="$GMIL" 'BEGIN{printf "%.3f", m/1000}')")
else
  PREDIM=()
fi
case $TOOL_G in
  *-w[0-9]*) WMIL=${TOOL_G##*-w}; TOOL_W=${TOOL_G%-w*}
             RTW=(--dia-rt-penalty-weight "$(awk -v m="$WMIL" 'BEGIN{printf "%.3f", m/1000}')") ;;
  *) WMIL=500; RTW=(); TOOL_W=$TOOL_G ;;
esac
case $WMIL in ''|*[!0-9]*) echo "bad RT penalty weight in $TOOL"; exit 2 ;; esac
case $TOOL_W in
  *-n[0-9]*) TOPN=${TOOL_W##*-n}; TOP=(--top-n $TOPN); TOOL_TOP=${TOOL_W%-n*} ;;
  *) TOPN=0; TOP=(); TOOL_TOP=$TOOL_W ;;
esac
case $TOPN in ''|*[!0-9]*) echo "bad top-n in $TOOL"; exit 2 ;; esac
case $TOOL_TOP in
  *-p[0-9]*) MS1P=${TOOL_TOP##*-p}; GATE=(--dia-ms1-tol-ppm $MS1P); TOOL_GATE=${TOOL_TOP%-p*} ;;
  *) MS1P=5; GATE=(); TOOL_GATE=$TOOL_TOP ;;
esac
case $MS1P in ''|*[!0-9.]*) echo "bad MS1 ppm in $TOOL"; exit 2 ;; esac
case $TOOL_GATE in
  *-fim) FIM=(--dia-fragment-mobility); TOOL_BASE=${TOOL_GATE%-fim} ;;
  *) FIM=(); TOOL_BASE=$TOOL_GATE ;;
esac
case $TOOL_BASE in
  *-msx)    SLICES=x; PREDICT=rt,ms2 ;;
  *-ms*-im) SLICES=${TOOL_BASE##*-ms}; SLICES=${SLICES%-im}; PREDICT=rt,ms2,im ;;
  *-ms*)    SLICES=${TOOL_BASE##*-ms}; PREDICT=rt,ms2 ;;
  *) echo "bad tool $TOOL: expected <name>-ms<N>, <name>-msx, <name>-ms<N>-im, or either with -fim"; exit 2 ;;
esac
# -msx passes no slice flag: for a build without --dia-mobility-slices (measured slicing only).
case $SLICES in
  x) SLICEF=() ;;
  ''|*[!0-9]*) echo "bad slice count in $TOOL"; exit 2 ;;
  *) SLICEF=(--dia-mobility-slices $SLICES) ;;
esac
B=$XR/bin/$LABEL/andes
[ "$(cat $XR/bin/$LABEL/COMMIT)" = "$COMMIT" ] || { echo "slot $LABEL is not at $COMMIT"; exit 1; }
# The output root is overridable so arms can be written to another fileset when one fills up. On
# 29 Dec the /nfs/research fileset reached 100 % and killed five arms mid-run, so R96_ROOT=<dir>
# sends an arm's output elsewhere, with the usual path as the default so every stored arm and every
# grading still resolves.
R=${R96_ROOT:-/nfs/research/juan/singj/pr654/r96}
O=$R/$TOOL/$DS
SC=${TMPDIR:-/tmp}/b96m-$SLURM_JOB_ID; mkdir -p $SC
# LOCALTMP=1 puts andes' scratch files (--temp-dir) on the node's local disk instead of next to the
# PIN on NFS: the pass-1 pool spill of a large run is about 190 GB (D1), written once, read twice.
if [ "${LOCALTMP:-0}" = 1 ]; then TMPF=(--temp-dir $SC/t); else TMPF=(); fi
test ! -e $O || { echo "exists $O"; exit 1; }
mkdir -p $O
CPU=$(lscpu | awk -F: '/Model name/{gsub(/^ +/,"",$2); print $2; exit}')
printf 'tool=%s\ndataset=%s\njob=%s\nnode=%s\ncpu=%s\ncpus=%s\nmem=%s\nthreads=%s\nruns=%s\nfasta=%s\nlabel=%s\ncommit=%s\nslices=%s\nslice_width_tth=%s\npredict=%s\nfragment_mobility=%s\nms1_gate_ppm=%s\ntop_n=%s\nindex_top_k=%s\nvote_ratio_pct=%s\nframe_merge=%s\nkeep_per_peptide=%s\npred_mobility_margin_milli=%s\nrt_penalty_weight_milli=%s\nseed=%s\nlocal_temp=%s\n' \
  $TOOL $DS $SLURM_JOB_ID "$(hostname)" "$CPU" ${SLURM_CPUS_PER_TASK:-} ${SLURM_MEM_PER_NODE:-} $T ${#IN[@]} $FA $LABEL $COMMIT $SLICES $XTTH $PREDICT ${#FIM[@]} $MS1P $TOPN $TOPK $RPCT $MERGE $PKEEP $GMIL $WMIL $SEEDN ${LOCALTMP:-0} > $O/metadata.txt
printf '%s\n' "${IN[@]}" > $O/inputs.txt
echo "tool $TOOL dataset $DS slices $SLICES predict $PREDICT fragment_mobility ${#FIM[@]} ms1_gate $MS1P runs ${#IN[@]} node $(hostname) cpu $CPU"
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
  printf '%q ' $B --spectrum "$f" --database $FA "${SPACE[@]}" --dia ${SLICEF[@]+"${SLICEF[@]}"} \
    ${FIM[@]+"${FIM[@]}"} ${GATE[@]+"${GATE[@]}"} ${TOP[@]+"${TOP[@]}"} ${IDXK[@]+"${IDXK[@]}"} ${RATIO[@]+"${RATIO[@]}"} ${FMERGE[@]+"${FMERGE[@]}"} ${KEEPP[@]+"${KEEPP[@]}"} ${VLN[@]+"${VLN[@]}"} ${SWID[@]+"${SWID[@]}"} ${PREDIM[@]+"${PREDIM[@]}"} ${RTW[@]+"${RTW[@]}"} ${TMPF[@]+"${TMPF[@]}"} --decoy-seed $SEEDN --predict $PREDICT --rescore --threads $T --quant-dir $O/q --output-pin $O/$r.pin >> $SC/andes_job.sh
  echo "> $O/$r.search.log 2>&1" >> $SC/andes_job.sh
done
for f in "${IN[@]}"; do
  r=$(basename "$f"); r=${r%.raw}; r=${r%.d}; r=${r%.wiff}; r=${r%.mzML}
  printf '%q ' $B quant extract --quant-dir $O/q --run "$r" --threads $T >> $SC/andes_job.sh
  echo "> $O/$r.extract.log 2>&1" >> $SC/andes_job.sh
done
printf '%q ' $B quant finalize --quant-dir $O/q -o $O/study --database $FA --enzyme trypsin \
  --fixed-mods "Carbamidomethyl (C)" --variable-mods "Oxidation (M)" --seed $SEEDN --threads $T >> $SC/andes_job.sh
echo "> $O/finalize.log 2>&1" >> $SC/andes_job.sh
cp $SC/andes_job.sh $O/andes_job.sh
/usr/bin/time -v -o $O.time bash $SC/andes_job.sh
rc=$?
rm -rf $SC
W_S=$(grep Elapsed $O.time | awk '{print $NF}'); RSS=$(grep "Maximum resident" $O.time | awk '{print $NF}')
U=$(grep "User time" $O.time | awk '{print $NF}'); S=$(grep "System time" $O.time | awk '{print $NF}')
echo "$TOOL $DS exit=$rc wall=$W_S maxrss_kb=$RSS user_s=$U sys_s=$S" | tee $O/summary.txt
exit $rc
