# 12:03: DIA finalize takes --database alone (pg.parquet); --output-parquet is rejected for DIA. Every andes job
# submitted before this point carries a bad finalize line, so: finalize-only for the finished ones, finalize-only
# after the running ones, and resubmission of the pending ones.
cd /nfs/research/juan/singj/pr654
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/r96
scancel 50875111 50875112 50875114 50875117 50875122 50875125
for ds in D2 D3 D5 D6 D7 D8a; do echo "andes-finalize $ds $(sbatch --parsable -J b96f-andes-$ds -o logs96/%x_%j.out bench96.sbatch andes-finalize $ds)"; done
for p in "D1 50871346" "D4 50871355" "CI-exploris 50875119" "CI-astral 50875120" "PXD015912 50875121"; do set -- $p
  echo "andes-finalize $1 $(sbatch --parsable -J b96f-andes-$1 -o logs96/%x_%j.out --dependency=afterany:$2 bench96.sbatch andes-finalize $1)"; done
rmj=$(sbatch --parsable -J rm-ci-dp -p standard -c 1 --mem=1G -t 30 -o logs96/%x_%j.out --wrap "rm -rf $W/andes/CI-diapasef $W/andes/CI-diapasef.time")
echo "andes CI-diapasef $(sbatch --parsable -J b96-andes-CI-diapasef -o logs96/%x_%j.out --dependency=afterok:$rmj bench96.sbatch andes CI-diapasef)"
for ds in PXD030304 PXD002952; do echo "andes $ds $(sbatch --parsable -J b96-andes-$ds -o logs96/%x_%j.out bench96.sbatch andes $ds)"; done
