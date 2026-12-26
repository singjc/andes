#!/bin/bash
#SBATCH -J fim-build
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 02:00:00
# build_fim.sbatch: builds the exp/dia-im-fragments slot (fragment ion mobility, andes PR work) from
# the fim.bundle uploaded next to this script. The slot's cargo target dir starts as a copy of the
# main703b target, so only the changed crates recompile. Clippy runs with the benchmark features and
# with default features, the two lint runs GitHub CI does, because a feature-gated change can pass one
# and fail the other.
set -uo pipefail
XR=/hps/nobackup/juan/pride/reanalysis/quantms-work/andes/2026-11-12_02_run_experiment-runner
B=/nfs/research/juan/singj/pr654/fim.bundle
COMMIT=${1:?commit}
[ -d "$XR/target/fim" ] || cp -a "$XR/target/main703b" "$XR/target/fim"
bash "$XR/tools/build.sh" fim "$COMMIT" "$B" || exit 1
sha256sum "$XR/bin/fim/andes"
"$XR/bin/fim/andes" --help 2>&1 | grep -i "fragment-mobility" || echo "FLAG MISSING FROM HELP"
cd "$XR/slot/fim" || exit 1
BENCH=/hps/nobackup/juan/pride/reanalysis/andes-training/bench-2026-10
export RUSTUP_HOME=$BENCH/env/rustup CARGO_HOME=$BENCH/env/cargo PATH=$BENCH/env/cargo/bin:$PATH
export CARGO_TARGET_DIR=$XR/target/fim
export DOTNET_ROOT=/homes/pst_prd/.dotnet PATH=/homes/pst_prd/.dotnet:$PATH
export DOTNET_CLI_HOME=$XR/tmp/dotnet_home NUGET_PACKAGES=$XR/tmp/nuget DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
cargo clippy --offline --locked --release --workspace --features "thermo timstof sciex" --all-targets -- -D warnings \
  > /dev/null 2> "$XR/logs/clippy_fim.err"; echo "clippy features rc=$?"
grep -E "^(error|warning)" -A7 "$XR/logs/clippy_fim.err" | head -40
cargo clippy --offline --locked --release --workspace --all-targets -- -D warnings \
  > /dev/null 2> "$XR/logs/clippy_default_fim.err"; echo "clippy default rc=$?"
grep -E "^(error|warning)" -A7 "$XR/logs/clippy_default_fim.err" | head -40
for p in input andes; do
  cargo test --offline --locked --release -p $p --features "thermo timstof sciex" > "$XR/logs/test_fim_$p.out" 2>&1
  echo "test $p rc=$?"
  grep "^test result" "$XR/logs/test_fim_$p.out" | awk '{p+=$4; f+=$6} END {print "  passed", p, "failed", f}'
  grep -E "^test .* FAILED|panicked" "$XR/logs/test_fim_$p.out" | head -10
done
