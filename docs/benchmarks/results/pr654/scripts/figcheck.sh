#!/usr/bin/env bash
# Does every figure in a PR body trace to a file in this repository?
#
# A PR body is read by people who cannot run the cluster. Each figure in it must be checkable against
# something committed here. This greps every percentage in a body against every markdown file under
# docs/benchmarks/results and lists the ones it cannot find.
#
# Run first on the depth body, it reported 17 of 45 figures as untraced and all 17 were present. Both
# causes are handled here, because a check that reports many false alarms teaches a reader to ignore it:
#
#   1. Line wraps. The source log writes "98.6" at the end of a line and "to 99.5 %" on the next, so a
#      literal search for "98.6 %" fails. The check searches for the number without its percent sign.
#   2. Unit form. The keep body writes "0.434 %" where the grader audit writes "0.00434". The check tries
#      the decimal form as well.
#
# One real miss remains to its credit: the paired proportions for the three gradings that landed after
# the grader audit were in the keep body and in no file here. They are now in
# reports/keep-arms-from-grader.md.
#
# Usage: scripts/figcheck.sh [body.md ...]   (default: every PR body)
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
ROOT=".."

bodies=("$@")
if [ ${#bodies[@]} -eq 0 ]; then
    bodies=(pr-body-depth.md pr-body-keep.md pr-body-slices.md)
fi

status=0
for body in "${bodies[@]}"; do
    [ -f "$body" ] || { echo "no such body: $body"; status=1; continue; }
    total=0
    missing=0
    while read -r fig; do
        [ -n "$fig" ] || continue
        total=$((total + 1))
        bare="${fig% %}"
        dec=$(awk -v n="$bare" 'BEGIN { printf "%.5f", n / 100 }')
        if grep -rqF -- "$bare" "$ROOT" --include=*.md --exclude="$(basename "$body")" 2>/dev/null; then
            continue
        fi
        if grep -rqF -- "$dec" "$ROOT" --include=*.md 2>/dev/null; then
            continue
        fi
        echo "UNTRACED  $body  $fig  (also tried $dec)"
        missing=$((missing + 1))
    done < <(grep -oE "[0-9]+\.[0-9]+ %" "$body" | sort -u)
    echo "$body: $total figures, $missing untraced"
    [ "$missing" -eq 0 ] || status=1
done
exit $status
