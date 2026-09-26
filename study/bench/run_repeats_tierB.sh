#!/usr/bin/env bash
# study/bench/run_repeats_tierB.sh [repeats]
#
# Times the adjoint of every repeat r0..r(repeats-1) of each Tier B function with study/bench, host
# and device (study/PROTOCOL.md §8, §12). Tier B has no dependencies, so repeat k is one build: a
# detached worktree of HEAD with every function's r<k> adjoint copied in from
# study/results/runs/B/<name>/full/r<k>.artifacts/. A repeat whose run produced no adjoint, or whose
# adjoint fails to build, leaves that function's entries out of r<k> (reported, not fatal).
# Records: study/results/perf/B-repeats/r<k>/<entry>.json (run_perf.sh format; git_dirty is true by
# construction, adjoint_sha256 names the repeat's adjoint). Pinned core, governor etc. as run_perf.sh.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
repeats="${1:-5}"
declare -A entries=(
  [roe_flux]="roe_flux" [burgers_steps]="burgers_steps_n16_m16" [lorenz_rk4]="lorenz_rk4_n32"
  [stencil_inplace]="stencil_inplace_k4_n4" [libor_pathwise]="libor_pathwise_nmat4 libor_pathwise_nmat40"
  [piecewise_mix]="piecewise_mix")
runs="$repo/study/results/runs/B"
out="$repo/study/results/perf/B-repeats"
for ((k = 0; k < repeats; k++)); do
  wt="/tmp/aad-study/perf-B-r$k"
  git -C "$repo" worktree remove --force "$wt" 2>/dev/null || true
  git -C "$repo" worktree add --detach -q "$wt" HEAD
  ents=()
  for n in "${!entries[@]}"; do
    a="$runs/$n/full/r$k.artifacts/${n}_adj.hpp"
    if [ -f "$a" ]; then cp "$a" "$wt/src/adjoint/"; ents+=(${entries[$n]}); else echo "[repeats] B r$k: $n produced no adjoint; skipped" >&2; fi
  done
  echo "[repeats] B r$k: build + time ${#ents[@]} entries" >&2
  "$wt/study/bench/run_perf.sh" "B-r$k" "${ents[@]}" >&2
  mkdir -p "$out/r$k"
  cp "$wt/study/results/perf/B-r$k/"*.json "$out/r$k/"
  git -C "$repo" worktree remove --force "$wt"
done
echo "[repeats] -> $out" >&2
