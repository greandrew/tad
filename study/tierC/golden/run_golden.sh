#!/bin/sh
# Runs the golden generator in the instrumented MAGRATHEA copy; output directory $1 (must not exist).
set -e
OUT=$(realpath -m "$1")
GOLD=${GOLD:-$HOME/Downloads/magrathea_golden}
BIN=$(realpath "$(dirname "$0")/../build/golden_gen")
mkdir "$OUT"
cd "$GOLD"
export GOLDEN_DIR="$OUT"
export GOLDEN_RATE_debye3=200003 GOLDEN_RATE_press=100003 GOLDEN_RATE_dP_EOS=20011 GOLDEN_RATE_pPprho_T=2003
export GOLDEN_RATE_pPpT_rho=2003 GOLDEN_RATE_density=2003 GOLDEN_RATE_dTdm=2003 GOLDEN_RATE_rhs=2003
export GOLDEN_RATE_evolve=211 GOLDEN_RATE_layer=1 GOLDEN_RATE_fitting_error=1
"$BIN" "$OUT" > "$OUT/log.txt" 2>&1
