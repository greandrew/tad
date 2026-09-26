#!/usr/bin/env bash
# study/hidden_tests/tierB/check.sh — build and run the Session B1 point check (no adjoint needed).
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
repo="$(cd "$here/../../.." && pwd)"
out="${TMPDIR:-/tmp}/aad-hidden-check"
mkdir -p "$out"
g++ -std=c++20 -O2 -Wall -Wextra -Werror -I"$repo/include" -I"$repo" -I"$repo/tests" -I"$repo/tests/adjoint" \
    "$here/check_points.cpp" -o "$out/check_points"
"$out/check_points"
