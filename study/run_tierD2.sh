#!/usr/bin/env bash
# study/run_tierD2.sh [variant ...]      (Tier D2, design (e): study/tierD_plan.md §8, PROTOCOL 2026-10-03)
#
# One run of each ablation variant per Tier B function (default variants: no-tbr no-rules no-skills bare), via
# study/run_batch.sh, records under study/results/runs/B/<name>/<variant>/r0.json. `no-skills` and `bare`
# sessions are capped at $STUDY_CAP_USD (default 10): a capped session ends as an error and counts as a failure.
# `no-reviewer` is not run: study/tierD/no_reviewer.py derives it from the full runs. Resumable (recorded runs
# are skipped); exit 6 (account limit) or 4 (harness error) stops. Clean tree required.
set -uo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$here/.."
export PATH="$HOME/anaconda3/bin:$PATH"
variants=${*:-no-tbr no-rules no-skills bare}
targets=(src/forward/tierB/roe_flux.hpp::roe_flux src/forward/tierB/burgers_steps.hpp::burgers_steps
         src/forward/tierB/lorenz_rk4.hpp::lorenz_rk4 src/forward/tierB/stencil_inplace.hpp::stencil_inplace
         src/forward/tierB/libor_pathwise.hpp::libor_pathwise src/forward/tierB/piecewise_mix.hpp::piecewise_mix)
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "run_tierD2: tracked changes in the tree" >&2; exit 4; }
for v in $variants; do
  case $v in
    no-skills|bare) export STUDY_STEP_BUDGET_USD="${STUDY_CAP_USD:-10}" ;;
    *) unset STUDY_STEP_BUDGET_USD ;;
  esac
  study/run_batch.sh B "$v" 1 "${targets[@]}"; c=$?
  { [ $c -eq 4 ] || [ $c -eq 6 ]; } && exit $c
done
exit 0
