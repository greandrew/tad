#!/usr/bin/env bash
# study/bench/run_repeats.sh [repeats]
#
# Times the adjoint of every repeat r0..r(repeats-1) of each Tier A function with study/bench (the
# r0 records of study/results/perf/A/ time only the installed adjoint). The five adjoints of one
# function share a name, so each repeat is built in its own detached worktree of HEAD with that
# repeat's adjoints copied in from study/results/runs/A/<name>/full/r<k>.artifacts/:
#   build 1: every function's r<k> adjoint except gmm_beta, which stays at the installed r0 (the
#            dependency gmm_loglik was derived against) -> all entries except gmm_beta_*
#   build 2: gmm_beta's r<k> adjoint (others as installed)                           -> gmm_beta_*
# Records: study/results/perf/A-repeats/r<k>/<entry>.json (run_perf.sh format; git_dirty is true by
# construction, adjoint_sha256 names the repeat's adjoint). Pinned core, governor etc. as run_perf.sh.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
repeats="${1:-5}"
funcs=(gmm_loglik gmm_log_wishart ba_reproj ba_weight llsq_term ode_rk4_step)
entries_other=(gmm_loglik_d2_k5 gmm_loglik_d10_k10 gmm_loglik_d20_k25 gmm_loglik_d32_k50 gmm_loglik_d64_k100
  gmm_log_wishart_d2_k5 gmm_log_wishart_d10_k10 gmm_log_wishart_d20_k25 gmm_log_wishart_d32_k50 gmm_log_wishart_d64_k100
  ba_reproj ba_weight llsq_term_m128 ode_rk4_step_n1000 ode_rk4_step_n10000 ode_rk4_step_n100000)
entries_beta=(gmm_beta_d2_k5 gmm_beta_d10_k10 gmm_beta_d20_k25 gmm_beta_d32_k50 gmm_beta_d64_k100)
runs="$repo/study/results/runs/A"
out="$repo/study/results/perf/A-repeats"
for ((k = 0; k < repeats; k++)); do
  for build in other beta; do
    wt="/tmp/aad-study/perf-r$k-$build"
    git -C "$repo" worktree remove --force "$wt" 2>/dev/null || true
    git -C "$repo" worktree add --detach -q "$wt" HEAD
    if [ "$build" = other ]; then
      for n in "${funcs[@]}"; do cp "$runs/$n/full/r$k.artifacts/${n}_adj.hpp" "$wt/src/adjoint/"; done
      ents=("${entries_other[@]}")
    else
      cp "$runs/gmm_beta/full/r$k.artifacts/gmm_beta_adj.hpp" "$wt/src/adjoint/"
      ents=("${entries_beta[@]}")
    fi
    echo "[repeats] r$k $build: build + time ${#ents[@]} entries" >&2
    AAD_STUDY_CUDA=0 "$wt/study/bench/run_perf.sh" "A-r$k" "${ents[@]}" >&2
    mkdir -p "$out/r$k"
    cp "$wt/study/results/perf/A-r$k/"*.json "$out/r$k/"
    git -C "$repo" worktree remove --force "$wt"
  done
done
echo "[repeats] -> $out" >&2
