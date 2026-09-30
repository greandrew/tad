#!/usr/bin/env bash
# study/bench/run_repeats_tierC.sh [repeats]
#
# Times every verified repeat r0..r(repeats-1) of the three host-only Tier C composites with study/bench
# (Session C3; the perf/C records time only the installed adjoints). Every repeat was derived against the
# installed r0 of its dependencies, so each (composite, k) is built in its own detached worktree of HEAD with
# only that composite's r<k> adjoint copied in from study/results/runs/C/<name>/full/r<k>.artifacts/ and every
# other adjoint as installed:
#   evolve_step r<k>      -> evolve_step
#   integrate_layer r<k>  -> integrate_layer_mantle, integrate_layer_core
#   shot_residual r<k>    -> shot_residual
# Records: study/results/perf/C-repeats/<name>/r<k>/<entry>.json (run_perf.sh format; git_dirty is true by
# construction, adjoint_sha256 names the repeat's adjoint). Host only; pinned core, governor as run_perf.sh.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
repeats="${1:-5}"
# STAGE=B (Session C4): the Stage B repeats (records in study/results/runs/C/ since the Stage A ones moved to
# study/results/stageA/runs/C/), their Stage B entries too, records in perf/C-B-repeats/
if [ "${STAGE:-A}" = "B" ]; then
  runs="$repo/study/results/runs/C"
  out="$repo/study/results/perf/C-B-repeats"
  declare -A entries=([evolve_step]="evolve_step" [integrate_layer]="integrate_layer_mantle integrate_layer_core integrate_layer_water"
                      [shot_residual]="shot_residual shot_residual_B")
else
  runs="$repo/study/results/stageA/runs/C"
  out="$repo/study/results/perf/C-repeats"
  declare -A entries=([evolve_step]="evolve_step" [integrate_layer]="integrate_layer_mantle integrate_layer_core" [shot_residual]="shot_residual")
fi
for n in evolve_step integrate_layer shot_residual; do
  for ((k = 0; k < repeats; k++)); do
    src="$runs/$n/full/r$k.artifacts/${n}_adj.hpp"
    if [ ! -f "$src" ]; then echo "[repeats] $n r$k: no adjoint artefact, skipped" >&2; continue; fi
    wt="/tmp/aad-study/perf-C${STAGE:+-$STAGE}-$n-r$k"
    git -C "$repo" worktree remove --force "$wt" 2>/dev/null || true
    git -C "$repo" worktree add --detach -q "$wt" HEAD
    cp "$src" "$wt/src/adjoint/"
    echo "[repeats] $n r$k: build + time ${entries[$n]}" >&2
    # shellcheck disable=SC2086
    AAD_STUDY_CUDA=0 "$wt/study/bench/run_perf.sh" "C-$n-r$k" ${entries[$n]} >&2
    mkdir -p "$out/$n/r$k"
    cp "$wt/study/results/perf/C-$n-r$k/"*.json "$out/$n/r$k/"
    git -C "$repo" worktree remove --force "$wt"
  done
done
echo "[repeats] -> $out" >&2
