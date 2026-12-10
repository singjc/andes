#!/bin/bash
#SBATCH --job-name=diann27-image
#SBATCH --partition=cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
set -euo pipefail
cd /nfs/research/juan/singj/pr654
singularity build --fakeroot diann-2.7.0.sif diann-2.7.0.def
singularity exec diann-2.7.0.sif diann-linux --version
sha256sum diann-2.7.0.sif > diann-2.7.0.sif.sha256
