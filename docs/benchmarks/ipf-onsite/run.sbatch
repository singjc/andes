#!/bin/bash
#SBATCH -t 04:00:00
#SBATCH --mem=200G
#SBATCH -c 32
#SBATCH -J ipf-onsite-run
#SBATCH -o /nfs/research/juan/singj/ipf-onsite-20261215/logs/run.%x.%j.out
# run.sbatch TAG CASE: one --localize ipf run of bin/TAG/andes, for the byte-for-byte comparison of
# upstream main with the branch that calls onsite for IPF.
#   dia : PXD004573 run 13 (TripleTOF 5600+, native .wiff), the 480 synthetic phosphopeptides,
#         --dia: peak-group evidence (co-elution) and peak-group pooling
#   dda : PXD009449 ProteomeTools PTM kit, phospho-Y, 3xHCD (mzML), human Swiss-Prot:
#         single-spectrum evidence (intensity tiers)
# Both declare Phospho (ST) with the phosphate loss and Phospho (Y) without, so phospho moves
# across S, T and Y through the declared-sibling rule.
set -euo pipefail
TAG=$1; CASE=$2
N=/nfs/research/juan/singj/ipf-onsite-20261215
W=/nfs/research/juan/singj/sciex-ipf-20261202
BIN=$N/bin/$TAG/andes
OUT=$N/runs/$CASE/$TAG; mkdir -p $OUT; cd $OUT
sha256sum $BIN > $OUT/bin.sha256
COMMON=(--rescore --localize ipf --ipf-debug --predict rt,ms2 --threads 32
  --output-pin $OUT/$CASE.pin --output-tsv $OUT/$CASE.tsv --output-parquet $OUT/qpx)
case $CASE in
  dia)
    $BIN --spectrum $W/data/conversion/raws/CHLUDWIG_K150309_013_SW_0/chludwig_K150309_013_SW_0.wiff \
      --database $W/fasta/psgs_synthetic.fasta --config $W/fasta/phospho.yaml \
      --fixed-mods "Carbamidomethyl (C), Label:13C(6)15N(2) (C-term K), Label:13C(6)15N(4) (C-term R)" \
      --dia --precursor-tol 40ppm --dia-ms1-tol-ppm 10 --max-missed-cleavages 3 --min-length 5 \
      --max-mods 3 --protocol phospho --psm-fdr 0.05 "${COMMON[@]}" > $OUT/$CASE.log 2>&1 ;;
  dda)
    $BIN --spectrum /nfs/research/juan/singj/raw_reanalysis_pilot_20261204/runs/wave9_PXD009449_PXD009449_57_49497461_58/mzml/02330a_BA4_4087_1_PTM_TrainKit_Ymod_Phospho_200fmol_3xHCD_R1.mzML \
      --database /hps/nobackup/juan/pride/reanalysis/databases/Homo-sapiens-uniprot-reviewed-contaminants-202605.fasta \
      --config $W/fasta/phospho.yaml --max-mods 2 "${COMMON[@]}" > $OUT/$CASE.log 2>&1 ;;
  *) echo "bad case $CASE"; exit 2 ;;
esac
rm -f andes-candidx-*.bin
echo "done $TAG $CASE"
