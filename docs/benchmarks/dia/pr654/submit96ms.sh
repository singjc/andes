# 19:13 mobility-slice sweep: andes PR 654 with --dia-mobility-slices 4, 8, 16 on the four diaPASEF sets, same
# resources and search space as the N = 1 arms (andes/<DS>). Outputs in r96/andes-ms<N>/<DS>.
cd /nfs/research/juan/singj/pr654
for n in 4 8 16; do for ds in D1 D6 D8a CI-diapasef; do
  echo "andes-ms$n $ds $(sbatch --parsable -J b96-andes-ms$n-$ds -o logs96/%x_%j.out bench96.sbatch andes-ms$n $ds)"; done; done
