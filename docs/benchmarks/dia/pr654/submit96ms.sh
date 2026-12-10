# 19:13 mobility-slice sweep: andes PR 654 with --dia-mobility-slices 4, 8, 16 on the four diaPASEF sets, same
# resources and search space as the N = 1 arms (andes/<DS>). Outputs in r96/andes-ms<N>/<DS>.
cd /nfs/research/juan/singj/pr654
for n in 4 8 16; do for ds in D1 D6 D8a CI-diapasef; do
  echo "andes-ms$n $ds $(sbatch --parsable -J b96-andes-ms$n-$ds -o logs96/%x_%j.out bench96.sbatch andes-ms$n $ds)"; done; done
# grading, one job per dataset once its three sweep arms end (N = 1 andes and DIA-NN arms graded alongside)
declare -A J=([D1]=51168648:51168653:51168660 [D6]=51168649:51168655:51168661 [D8a]=51168650:51168657:51168663
              [CI-diapasef]=51168651:51168658:51168666)
for ds in D1 D6 D8a CI-diapasef; do
  echo "grade-ms $ds $(sbatch --parsable -J g96ms-$ds -o logs96/%x_%j.out --dependency=afterany:${J[$ds]} grade96.sbatch $ds \
    "andes andes-ms4 andes-ms8 andes-ms16 diann" ms/$ds)"; done
