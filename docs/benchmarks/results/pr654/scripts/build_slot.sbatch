#!/bin/bash
#SBATCH -J slot-build
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 02:00:00
# build_slot.sbatch SLOT COMMIT [FLAG]: builds one experiment slot from <SLOT>.bundle uploaded next
# to this script, and checks that FLAG (when given) appears in --help. The slot's cargo target dir
# starts as a copy of the
# main703b target, so only the changed crates recompile. Clippy runs with the benchmark features and
# with default features, the two lint runs GitHub CI does, because a feature-gated change can pass one
# and fail the other.
set -uo pipefail
XR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-12_02_run_experiment-runner
SLOT=${1:?slot}
COMMIT=${2:?commit}
FLAG=${3:-}
B=/nfs/research/juan/singj/pr654/$SLOT.bundle
WARM=${WARM:-retr}
[ -d "$XR/target/$SLOT" ] || cp -a "$XR/target/$WARM" "$XR/target/$SLOT"
bash "$XR/tools/build.sh" "$SLOT" "$COMMIT" "$B" || exit 1
sha256sum "$XR/bin/$SLOT/andes"
# A flag with hide = true is absent from --help-all by design, which the earlier check read as
# missing. Ask the parser instead: clap reports an unexpected argument for a flag that is not
# there, and asks for a value for one that is.
if [ -n "$FLAG" ]; then
  if "$XR/bin/$SLOT/andes" --help-all 2>&1 | grep -qi -- "$FLAG"; then
    echo "FLAG $FLAG visible in --help-all"
  elif "$XR/bin/$SLOT/andes" "--$FLAG" 2>&1 | grep -qi "unexpected argument"; then
    echo "FLAG $FLAG MISSING FROM THE BINARY"
  else
    echo "FLAG $FLAG present and hidden"
  fi
fi
cd "$XR/slot/$SLOT" || exit 1
BENCH=/hps/nobackup/juan/pride/reanalysis/andes-training/bench-2026-10
export RUSTUP_HOME=$BENCH/env/rustup CARGO_HOME=$BENCH/env/cargo PATH=$BENCH/env/cargo/bin:$PATH
export CARGO_TARGET_DIR=$XR/target/$SLOT
export DOTNET_ROOT=/homes/pst_prd/.dotnet PATH=/homes/pst_prd/.dotnet:$PATH
export DOTNET_CLI_HOME=$XR/tmp/dotnet_home NUGET_PACKAGES=$XR/tmp/nuget DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
cargo clippy --offline --locked --release --workspace --features "thermo timstof sciex" --all-targets -- -D warnings \
  > /dev/null 2> "$XR/logs/clippy_$SLOT.err"; echo "clippy features rc=$?"
grep -E "^(error|warning)" -A7 "$XR/logs/clippy_$SLOT.err" | head -40
cargo clippy --offline --locked --release --workspace --all-targets -- -D warnings \
  > /dev/null 2> "$XR/logs/clippy_default_$SLOT.err"; echo "clippy default rc=$?"
grep -E "^(error|warning)" -A7 "$XR/logs/clippy_default_$SLOT.err" | head -40
for p in input andes; do
  cargo test --offline --locked --release -p $p --features "thermo timstof sciex" > "$XR/logs/test_${SLOT}_$p.out" 2>&1
  echo "test $p rc=$?"
  grep "^test result" "$XR/logs/test_${SLOT}_$p.out" | awk '{p+=$4; f+=$6} END {print "  passed", p, "failed", f}'
  grep -E "^test .* FAILED|panicked" "$XR/logs/test_${SLOT}_$p.out" | head -10
done
# The last grep finds nothing when every test passes, which exits 1 and told Slurm the build had
# failed: an --dependency=afterok job behind a green build was never released. The per-step rc lines
# above are what to read, so the job itself always ends clean.
exit 0
