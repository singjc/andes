# 13:16 attempt 2 (outputs on /nfs/research): every andes arm from scratch (the /hps fileset filled up and the andes
# arms were deleted by clean96.sh), the failed OpenDIA arms D1 and CI-astral, and PXD002952 for all tools on mzML.
cd /nfs/research/juan/singj/pr654
mkdir -p r96 && chmod a+rwX r96
cv=$(sbatch --parsable -J cv-PXD002952 -o logs96/%x_%A_%a.out --array=0-5 convert_sciex.sbatch PXD002952); echo "conv PXD002952 $cv"
for ds in D1 D2 D3 D4 D5 D6 D7 D8a CI-diapasef CI-exploris CI-astral PXD015912 PXD030304; do
  echo "andes $ds $(sbatch --parsable -J b96-andes-$ds -o logs96/%x_%j.out bench96.sbatch andes $ds)"; done
for ds in D1 CI-astral; do echo "opendia $ds $(sbatch --parsable -J b96-opendia-$ds -o logs96/%x_%j.out bench96.sbatch opendia $ds)"; done
for t in andes diann opendia; do echo "$t PXD002952 $(sbatch --parsable -J b96-$t-PXD002952 -o logs96/%x_%j.out --dependency=afterok:$cv bench96.sbatch $t PXD002952)"; done
