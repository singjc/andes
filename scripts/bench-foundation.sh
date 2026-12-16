#!/usr/bin/env bash
# Foundation benchmark wrapper. Supply a complete Andes prediction command after --.
# Example: ./scripts/bench-foundation.sh -- andes search ...
set -euo pipefail
if [[ ${1:-} != "--" || $# -lt 2 ]]; then
  echo "usage: $0 -- <prediction command> [args...]" >&2
  exit 2
fi
shift
/usr/bin/time -v "$@" 2>&1 | awk '
  /Elapsed \(wall clock\) time/ { wall=$0 }
  /Maximum resident set size/ { rss=$0 }
  END { print wall; print rss }
'
