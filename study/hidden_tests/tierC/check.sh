#!/usr/bin/env bash
# study/hidden_tests/tierC/check.sh — checks of the Tier C hidden tests (no adjoint needed; C1, revised C2):
#  1. check_points: every hidden spec passes the real verify.hpp drivers (V1-V3, _io) with a forward-mode
#     reference adjoint standing in for a correct adjoint;
#  2. every test_<name>.cpp compiles and links against signature-only stubs of the DESIGN §4 adjoints
#     (generated in a temporary directory, not kept) and lists its test cases.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
repo="$(cd "$here/../../.." && pwd)"
out="${TMPDIR:-/tmp}/aad-hidden-check-C"
rm -rf "$out"
mkdir -p "$out/stubs/src/adjoint"
flags=(-std=c++20 -O2 -Wall -Wextra -Werror -I"$repo/include" -I"$repo" -I"$repo/tests" -I"$repo/tests/adjoint")
g++ "${flags[@]}" "$here/check_points.cpp" -o "$out/check_points"
"$out/check_points"

stub() {   # stub <name> <parameter list after template <class T>>
    printf '#pragma once\n#include <aad/aad.hpp>\ntemplate <class T>\nvoid %s_adj(%s) {}\n' "$1" "$2" > "$out/stubs/src/adjoint/$1_adj.hpp"
}
A='aad::ad<T>&'
V3='aad::ad<T> (&)[3]'
stub debye3 "$A, $A"
stub eos_press "$A, $A, int, $A"
stub eos_dP "$A, $A, int, int, $A"
stub eos_density "$A, $A, $A, int, $A"
stub eos_dTdm "$A, $A, $A, $A, int, $A"
stub hydro_rhs "$A, $V3, $A, $A, int, int, $V3, $A"
stub rkf45_step "$A, $A, $V3, $V3, $A, $A, int, int, $V3, T (&)[3], $V3, $A"
stub rkf45_hnew "$A, $V3, $V3, T, $A"
stub evolve_step "$A, $V3, $A, $A, $V3, int, $A, $A, T, int, int, $V3, $V3, $A, T&, int&, $A"
stub integrate_layer "$A, $V3, $A, $A, $A, $A, T, T, int, int, int, aad::ad<T> (&)[4], T (&)[4]"
stub shot_residual "$A, $A, $A, $A, $A, $A, T, T, T, $V3"   # Stage B: fm added (C4)
stub mode8_loglik "$A, $A, T, T, T, T, $A"
for t in "$here"/test_*.cpp; do
    n="$(basename "$t" .cpp)"
    g++ "${flags[@]}" -I"$out/stubs" -I"$here" "$t" -o "$out/$n"
    printf '%-28s compiles against the stubs: %s test cases\n' "$n" "$("$out/$n" --list-test-cases | grep -c '^hidden V')"
done
