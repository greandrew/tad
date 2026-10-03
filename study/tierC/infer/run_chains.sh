#!/usr/bin/env bash
# study/tierC/infer/run_chains.sh [steps] — the C3 Metropolis–Hastings runs: variants corrected and mode8,
# 4 chains each with seeds 20260929 + c (equal seeds in both variants, so equal proposal streams), one process
# per chain pinned to its own physical core (CPUs 6, 8, …, 20; core 2 and its CCX stay free for timing), from
# the MAGRATHEA root. Writes study/results/tierC/inference/chains/<variant>_c<c>.tsv.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
steps="${1:-5000}"
bin="$repo/study/tierC/build/infer"
out="$repo/study/results/tierC/inference/chains"; mkdir -p "$out"
cd "${MAG:-$HOME/Downloads/Magrathea}"
cpus=(6 8 10 12 14 16 18 20); i=0
for v in corrected mode8; do
  for c in 0 1 2 3; do
    taskset -c "${cpus[$i]}" "$bin" mcmc "$v" $((20260929 + c)) "$steps" "$out/${v}_c$c.tsv" &
    i=$((i + 1))
  done
done
wait
echo "[chains] done: $steps steps x 8 -> $out"
