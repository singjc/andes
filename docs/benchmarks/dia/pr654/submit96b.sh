cd /nfs/research/juan/singj/pr654
scancel 50871367 50871370 50871373 50871376 50871377 50871378 50871381 50871384 50871345
sleep 3
f8=$(sbatch --parsable -J b96f-andes-D8a -o logs96/%x_%j.out bench96.sbatch andes-finalize D8a); echo "andes-finalize D8a $f8"
for p in "D1 50871346" "D2 50871349" "D3 50871352" "D4 50871355" "D5 50871358" "D6 50871361" "D7 50871364"; do set -- $p
  echo "andes-finalize $1 $(sbatch --parsable -J b96f-andes-$1 -o logs96/%x_%j.out --dependency=afterany:$2 bench96.sbatch andes-finalize $1)"; done
for ds in CI-diapasef CI-exploris CI-astral PXD015912; do echo "andes $ds $(sbatch --parsable -J b96-andes-$ds -o logs96/%x_%j.out bench96.sbatch andes $ds)"; done
echo "andes PXD030304 $(sbatch --parsable -J b96-andes-PXD030304 -o logs96/%x_%j.out --dependency=afterok:50871344 bench96.sbatch andes PXD030304)"
st=$(sbatch --parsable -J stage2952 -p standard -c 2 --mem=4G -t 1-00:00:00 stage_pxd002952.sbatch); echo "stage2952 $st"
cv=$(sbatch --parsable -J cv-PXD002952 -o logs96/%x_%j.out --dependency=afterok:$st convert_sciex.sbatch PXD002952); echo "conv PXD002952 $cv"
for t in andes opendia; do echo "$t PXD002952 $(sbatch --parsable -J b96-$t-PXD002952 -o logs96/%x_%j.out --dependency=afterok:$st bench96.sbatch $t PXD002952)"; done
echo "diann PXD002952 $(sbatch --parsable -J b96-diann-PXD002952 -o logs96/%x_%j.out --dependency=afterok:$cv bench96.sbatch diann PXD002952)"
