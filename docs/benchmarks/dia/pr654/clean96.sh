#!/bin/bash
#SBATCH -p standard
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 4:00:00
# clean96.sh: the juan /hps/nobackup fileset is full (100T, 8 GB free); andes finalize, an andes search and three
# OpenDIA runs failed with "Disk quota exceeded". Frees the superseded and failed outputs of this benchmark only:
# the cancelled 4-16 CPU runs ($W/andes, $W/diann), every r96 andes arm (all rerun from scratch on /nfs/research),
# and the failed OpenDIA arms D1, CI-astral, PXD002952. Logs, timings and summaries are kept on /nfs first.
set -u
W=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench
K=/nfs/research/juan/singj/pr654/r96_attempt1; mkdir -p $K
cd $W/r96 && find andes opendia diann -maxdepth 2 \( -name "*.log" -o -name "*.time" -o -name "summary*.txt" -o -name "metadata.txt" \
  -o -name "inputs.txt" -o -name "hashes.txt" -o -name "*job.sh" \) -size -50M | tar -czf $K/r96_attempt1_logs.tgz -T -
ls -la $K
rm -rf $W/andes $W/diann $W/r96/andes $W/r96/andes*.time
for d in D1 CI-astral PXD002952; do rm -rf $W/r96/opendia/$d $W/r96/opendia/$d.time; mv $W/r96/opendia/$d.log $K/opendia_$d.log 2>/dev/null; done
rm -rf $W/sciex/PXD002952/mzml
df -h /hps/nobackup | tail -1
