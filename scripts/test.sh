#!/usr/bin/env bash
#
# Run the dependency-free lua-chem test suite.
#
#   ./scripts/test.sh              # everything
#   ./scripts/test.sh selection    # files whose name matches
#
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
exec "${LUAJIT:-luajit}" "$root/tests/run.lua" "$@"
