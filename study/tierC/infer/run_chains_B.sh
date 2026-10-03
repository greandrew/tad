#!/usr/bin/env bash
# study/tierC/infer/run_chains_B.sh [steps] — the C4 (Stage B) Metropolis–Hastings runs: variants corrected (broad
# prior), earth (Earth-like mantle-to-core ratio) and mode8 (Mode 8's L = 3 sampler as written), 4 chains each with
# seeds 20260930 + c, one process per chain pinned to its own logical CPU outside core 2's CCX, from the MAGRATHEA
# root. Writes study/results/tierC/stageB/inference/chains/<variant>_c<c>.tsv.
# VARIANTS="corrected mode8" CHAINS=12 CPUS="0 1 ... 23" run_chains_B.sh 20000: the C4 re-run of the broad-prior chains
# (experimenter's decision 2026-10-03: the 4 x 5000-step chains missed R̂ <= 1.01 / ESS >= 400; kept in chains_5000/).
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
steps="${1:-5000}"
bin="${INFER_B_BIN:-$repo/study/tierC/build/infer_B}"
out="$repo/study/results/tierC/stageB/inference/chains"; mkdir -p "$out"
cd "${MAG:-$HOME/Downloads/Magrathea}"
read -r -a cpus <<< "${CPUS:-6 8 10 12 14 16 18 20 22 7 9 11}"; i=0
for v in ${VARIANTS:-corrected earth mode8}; do
  for ((c = 0; c < ${CHAINS:-4}; c++)); do
    taskset -c "${cpus[$i]}" "$bin" mcmc "$v" $((20260930 + c)) "$steps" "$out/${v}_c$c.tsv" 2>/dev/null &
    i=$((i + 1))
  done
done
wait
echo "[chains] done: $steps steps x ${CHAINS:-4} chains x (${VARIANTS:-corrected earth mode8}) -> $out"
