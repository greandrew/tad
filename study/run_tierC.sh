#!/usr/bin/env bash
# study/run_tierC.sh — Session C2: Tier C derivation runs, leaves first (PROTOCOL.md §7, §13).
# For each dependency level: run_batch.sh (5 repeats, full), then install the lowest verified repeat of each
# function verbatim (study/install_repeat.py), rebuild, run the host tests and check_stale.py, and commit, so
# the next level's snapshots see the verified dependencies. Stops at the first level where a function has no
# verified repeat, or where the build, tests or registry check fail. Resumable: run_batch.sh skips recorded
# repeats and an installed function is re-installed identically.
set -euo pipefail
repo="$(cd "$(dirname "$0")/.." && pwd)"
cd "$repo"
F=src/forward/tierC
levels=(
  "debye3 rkf45_hnew mode8_loglik"
  "eos_press"
  "eos_dP"
  "eos_density eos_dTdm"
  "hydro_rhs"
  "rkf45_step"
  "evolve_step"
  "integrate_layer"
  "shot_residual"
)
session="C2"
pfx=""
# Stage B (Session C4, study/tierC_stageB_plan.md §2d): the six changed functions and the three that are stale
# transitively, leaves first; debye3, rkf45_hnew and mode8_loglik stay installed. STAGE=B study/run_tierC.sh [level]
if [ "${STAGE:-A}" = "B" ]; then
  levels=(
    "eos_press eos_dP"
    "eos_density eos_dTdm"
    "hydro_rhs"
    "rkf45_step"
    "evolve_step"
    "integrate_layer"
    "shot_residual"
  )
  session="C4"
  pfx="B"
fi
start="${1:-1}"   # first level to run (levels below are assumed installed and committed)
for i in "${!levels[@]}"; do
  lv=$((i + 1)); [ "$lv" -lt "$start" ] && continue; names=(${levels[$i]}); targets=()
  for n in "${names[@]}"; do targets+=("$F/$n.hpp::$n"); done
  echo "[tierC] level $lv: ${names[*]}"
  [ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "[tierC] tree not clean before level $lv" >&2; exit 2; }
  study/run_batch.sh C full "${REPEATS:-5}" "${targets[@]}"   # REPEATS=1 (C4): one derivation per function
  for n in "${names[@]}"; do python3 study/install_repeat.py C "$n"; done
  cmake --build build -j > /dev/null
  # Stage B: the adjoints of later levels are still the stale Stage A ones (their tests differentiate the old
  # forwards), so their tests are left out until their own level installs the re-derived adjoint
  later="$(printf '%s\n' "${levels[@]:$lv}" | tr ' ' '\n' | grep -v '^$' | paste -sd'|' -)"
  exclude=()
  [ "${STAGE:-A}" = "B" ] && [ -n "$later" ] && exclude=(-E "^adjoint_($later)\$")
  ctest --test-dir build --output-on-failure "${exclude[@]}" > "study/results/runs/C/${pfx}level$lv.ctest.log" 2>&1 \
    || { echo "[tierC] host tests failed after level $lv (study/results/runs/C/${pfx}level$lv.ctest.log)" >&2; exit 3; }
  # Stage B: later levels are stale until their turn (the report is kept in the level's log), so it is not fatal there
  if [ "${STAGE:-A}" = "B" ]; then python3 tools/check_stale.py >> "study/results/runs/C/${pfx}level$lv.ctest.log" 2>&1 || true
  else python3 tools/check_stale.py; fi
  # batch.log stays uncommitted until the end: the batch appends to it on every run, and a tracked, modified
  # file would mark every later run's record git_dirty (it did for levels 2-3 before this fix).
  git add adjoints.toml src/adjoint tests/adjoint "study/results/runs/C/${pfx}level$lv.ctest.log"
  git add $(git ls-files --others --exclude-standard study/results/runs/C | grep -v '/batch.log$') 2>/dev/null || true
  git commit -q -m "study($session): Tier C ${STAGE:-A} level $lv — ${names[*]}: ${REPEATS:-5} repeat(s) each, lowest verified repeat installed

Co-Authored-By: Claude Opus 5.5 (1M context) <noreply@anthropic.com>"
  echo "[tierC] level $lv committed: $(git log --oneline -1)"
done
cp study/results/runs/C/batch.log "study/results/runs/C/batch-$(date +%Y%m%d-%H%M).log"
git add study/results/runs/C/batch-*.log && git commit -q -m "study($session): Tier C batch log

Co-Authored-By: Claude Opus 5.5 (1M context) <noreply@anthropic.com>" || true
echo "[tierC] all levels done"
