#!/usr/bin/env bash
# 試験をまとめて回す。使い方は tests/README.md。
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
work="$(mktemp -d)"
if [[ "${1:-}" = "--keep" ]]; then echo "work: $work"; else trap 'rm -rf "$work"' EXIT; fi
bash "$here/test_mapping.sh" "$work/mapping"
Rscript "$here/test_stats.R" "$work/stats"
echo "[OK] all tests passed"
