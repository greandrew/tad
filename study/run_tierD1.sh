#!/usr/bin/env bash
# study/run_tierD1.sh detect | runs        (Tier D1, design (e): study/tierD_plan.md §8, PROTOCOL 2026-10-03)
#
#   detect  for each of the 10 functions and every class in study/tierD/mutations.toml (M1-M7, M8a-d):
#           mutate.py apply -> mutate.py detect (hook, check_stale, the old adjoint's own and hidden tests
#           against the mutated forward; builds only for M1-M7) -> mutate.py revert. No agent run, no cost.
#   runs    for the 5 run functions x M3, M4, M5, M7: apply -> run_batch.sh D-maint maint-<M> 1 <target>
#           -> revert. Resumable: a recorded run is skipped by run_batch.sh; exit 6 (account limit) stops.
#
# Clean tree required. Records and detect files are untracked while the mutation branch is checked out and
# survive the switch back; commit them on the base branch afterwards (never while a batch appends to a log).
set -uo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$here/.."
export PATH="$HOME/anaconda3/bin:$PATH"
py=python3

declare -A FWD=(
  [gmm_beta]=src/forward/gradbench/gmm_beta.hpp [ode_rk4_step]=src/forward/gradbench/ode_rk4_step.hpp
  [ba_reproj]=src/forward/gradbench/ba_reproj.hpp [lorenz_rk4]=src/forward/tierB/lorenz_rk4.hpp
  [stencil_inplace]=src/forward/tierB/stencil_inplace.hpp [piecewise_mix]=src/forward/tierB/piecewise_mix.hpp
  [libor_pathwise]=src/forward/tierB/libor_pathwise.hpp [debye3]=src/forward/tierC/debye3.hpp
  [eos_dTdm]=src/forward/tierC/eos_dTdm.hpp [hydro_rhs]=src/forward/tierC/hydro_rhs.hpp )
DETECT_FUNCS="gmm_beta ode_rk4_step ba_reproj lorenz_rk4 stencil_inplace piecewise_mix libor_pathwise debye3 eos_dTdm hydro_rhs"
RUN_FUNCS="${D1_FUNCS:-gmm_beta ode_rk4_step lorenz_rk4 piecewise_mix debye3}"
RUN_CLASSES="${D1_CLASSES:-M3 M4 M5 M7}"

[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "run_tierD1: tracked changes in the tree" >&2; exit 4; }
case "${1:-}" in
  detect)
    for f in $DETECT_FUNCS; do
      for m in M1 M2 M3 M4 M5 M6 M7 M8a M8b M8c M8d; do
        [ -e "study/results/tierD/maint/$f/$m.detect.json" ] && { echo "[D1] $f $m detected already"; continue; }
        $py study/mutate.py apply "$f" "$m" || exit 4
        $py study/mutate.py detect "$f" "$m"; c=$?
        $py study/mutate.py revert || exit 4
        [ $c -eq 0 ] || { echo "[D1] detect $f $m failed ($c)" >&2; exit 4; }
      done
    done ;;
  runs)
    for f in $RUN_FUNCS; do
      for m in $RUN_CLASSES; do
        [ -e "study/results/runs/D-maint/$f/maint-$m/r0.json" ] && { echo "[D1] $f $m recorded already"; continue; }
        $py study/mutate.py apply "$f" "$m" || exit 4
        STUDY_NOTE="Tier D1 maintenance run, mutation $m" study/run_batch.sh D-maint "maint-$m" 1 "${FWD[$f]}::$f"; c=$?
        $py study/mutate.py revert || exit 4
        { [ $c -eq 4 ] || [ $c -eq 6 ]; } && exit $c
      done
    done ;;
  *) sed -n '2,13p' "$0" | sed 's/^# \{0,1\}//'; exit 4 ;;
esac
exit 0
