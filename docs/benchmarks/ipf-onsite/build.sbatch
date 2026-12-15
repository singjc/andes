#!/bin/bash
#SBATCH -t 03:00:00
#SBATCH --mem=32G
#SBATCH -c 16
#SBATCH -J ipf-onsite-build
#SBATCH -o /nfs/research/juan/singj/ipf-onsite-20261215/logs/build.%j.out
# build.sbatch REPO REF TAG: builds andes (release, --features sciex) at REF of REPO into bin/TAG/andes, with
# its resources/ beside it,
# in the rust 1.88 container used for the earlier SCIEX IPF runs. Used to compare upstream main with
# the branch that calls onsite for IPF (bigbio/andes#656).
set -euo pipefail
REPO=$1; REF=$2; TAG=$3
N=/nfs/research/juan/singj/ipf-onsite-20261215
SIF=/nfs/research/juan/singj/opendia/andes-dia-20261116/in/rust-1.88-bullseye.sif
mkdir -p $N/cargo-home $N/bin $N/src
S=$N/src/$TAG
[ -d $S ] || git clone -q $REPO $S
git -C $S fetch -q origin $REF
git -C $S checkout -q --detach FETCH_HEAD
git -C $S log --oneline -1
singularity exec --cleanenv --bind "$N:/w" --pwd /w/src/$TAG \
  --env CARGO_HOME=/w/cargo-home,CARGO_TARGET_DIR=/w/target-$TAG,RUSTUP_TOOLCHAIN=1.88.0 \
  $SIF bash -c 'export PATH=/usr/local/cargo/bin:$PATH; cargo build --release --locked -p andes --features sciex -j 16'
mkdir -p $N/bin/$TAG
cp $N/target-$TAG/release/andes $N/bin/$TAG/andes
rm -rf $N/bin/$TAG/resources && cp -r $S/resources $N/bin/$TAG/resources
git -C $S rev-parse HEAD > $N/bin/$TAG/commit
sha256sum $N/bin/$TAG/andes
echo built
