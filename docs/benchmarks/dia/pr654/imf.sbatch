#!/bin/bash
#SBATCH -p standard
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 1:00:00
H=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-12-10_04_test_pr654-multibench/r96/diann
C=/nfs/research/juan/singj/opendia
export PYTHONPATH=/nfs/research/juan/singj/ionquant-20261130/python-deps-20261203
PY=/hps/software/users/juan/pride/anaconda3/envs/techsdrf_env/bin/python3
cd /nfs/research/juan/singj/pr654/eval
$PY im_feasibility.py $H/D8a/report.parquet $C/evshare-20261126/data/20210507_TIMS01_LC01_PaSk_SA_HeLa_400ng_diaPASEF_high_speed_A1_1_7546.d imf_D8a.json
$PY im_feasibility.py $H/CI-diapasef/report.parquet $C/ci-benchmark/data/diapasef/LFQ_timsTOFPro_diaPASEF_Condition_A_Sample_Alpha_01.d imf_CIdp.json
