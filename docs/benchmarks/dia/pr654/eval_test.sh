#!/bin/bash
# eval_test.sh: smoke test of the extended evaluator (quant centring) on the OpenDIA alpha.3 CI astral run.
CI=/nfs/research/juan/singj/opendia/ci-benchmark
PY=/hps/software/users/juan/pride/anaconda3/envs/techsdrf_env/bin/python3
export PYTHONPATH=/nfs/research/juan/singj/ionquant-20261130/python-deps-20261203 OPENBLAS_NUM_THREADS=1
cd /nfs/research/juan/singj/pr654/eval
$PY eval_bench.py /nfs/research/juan/singj/pr654/eval/test.json $CI/runs/0.1.0-alpha.3/astral $CI/fasta/hye_fdrbench.fasta pxd046444
