cd /nfs/research/juan/singj/pr654
c15=$(sbatch --parsable -J cv-PXD015912 -o logs96/%x_%j.out convert_sciex.sbatch PXD015912)
c30=$(sbatch --parsable -J cv-PXD030304 -o logs96/%x_%j.out convert_sciex.sbatch PXD030304)
c29=$(sbatch --parsable -J cv-PXD002952 -o logs96/%x_%j.out --dependency=afterok:50869998 convert_sciex.sbatch PXD002952)
echo conv $c15 $c30 $c29
for ds in D1 D2 D3 D4 D5 D6 D7 CI-diapasef CI-exploris CI-astral; do for t in andes diann opendia; do
  echo "$t $ds $(sbatch --parsable -J b96-$t-$ds -o logs96/%x_%j.out bench96.sbatch $t $ds)"; done; done
for t in andes opendia; do
  echo "$t PXD015912 $(sbatch --parsable -J b96-$t-PXD015912 -o logs96/%x_%j.out bench96.sbatch $t PXD015912)"
  echo "$t PXD030304 $(sbatch --parsable -J b96-$t-PXD030304 -o logs96/%x_%j.out --dependency=afterok:$c30 bench96.sbatch $t PXD030304)"
  echo "$t PXD002952 $(sbatch --parsable -J b96-$t-PXD002952 -o logs96/%x_%j.out --dependency=afterok:50869998 bench96.sbatch $t PXD002952)"
done
echo "diann PXD015912 $(sbatch --parsable -J b96-diann-PXD015912 -o logs96/%x_%j.out --dependency=afterok:$c15 bench96.sbatch diann PXD015912)"
echo "diann PXD030304 $(sbatch --parsable -J b96-diann-PXD030304 -o logs96/%x_%j.out --dependency=afterok:$c30 bench96.sbatch diann PXD030304)"
echo "diann PXD002952 $(sbatch --parsable -J b96-diann-PXD002952 -o logs96/%x_%j.out --dependency=afterok:$c29 bench96.sbatch diann PXD002952)"
