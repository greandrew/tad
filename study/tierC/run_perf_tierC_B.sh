#!/usr/bin/env bash
# study/tierC/run_perf_tierC_B.sh — every Tier C Stage B timing (Session C4; the Stage A runner run_perf_tierC.sh stays),
# one after another on the pinned core (STUDY_PERF_CORE, default 2), so that no two timed jobs share the machine:
#   1. per-function adjoint/primal with the installed Stage B adjoints: the C3 entries (core and mantle phases,
#      the two-layer shot) and the Stage B ones (the ice phases, the hydrosphere layer, the three-layer shot)
#                                                                          study/bench/run_perf.sh C-B -> perf/C-B/
#   2. whole gradient: T_primal, T_grad (dual3, adj3), centred differences (6 solves), parts at x*; 20 runs after 3
#      warm-ups at B1, B2, B3 and at the MAPs (MAPS="name M fc fm;..." after map_lbfgs_B.py)   -> perf/C-B-gradient/
#   3. where shot_residual_adj's time goes (profiling copy of the Stage B headers, exact counts) -> perf/C-B-prof/
#   4. peak heap of the host-only adjoints (water layer, three-layer shot; the C3 modes)          -> perf/C-B-memory/
#   5. CoDiPack / Enzyme baselines, g++/clang × -O2/-O3                                            -> perf/C-B-baselines/
#   6. every verified repeat of the three composites                                               -> perf/C-B-repeats/
# Steps can be chosen: run_perf_tierC_B.sh 2 4. Device timing stays off (nvcc 13.0 fault, PROTOCOL 2026-09-29).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
core="${STUDY_PERF_CORE:-2}"
mag="${MAG:-$HOME/Downloads/Magrathea}"
steps=("$@"); [ ${#steps[@]} -eq 0 ] && steps=(1 2 3 4 5 6)
names=(debye3 rkf45_hnew mode8_loglik eos_press eos_dP eos_density eos_dTdm hydro_rhs rkf45_step evolve_step
       integrate_layer_mantle integrate_layer_core shot_residual
       eos_press_ice eos_dP_ice eos_density_ice eos_dTdm_ice hydro_rhs_ice rkf45_step_ice integrate_layer_water shot_residual_B)
gov="$(cat /sys/devices/system/cpu/cpu$core/cpufreq/scaling_governor 2>/dev/null || echo unknown)"
cd "$repo"
make -C study/tierC -s stageB > /dev/null
meta="import json,sys,subprocess; d=json.loads(sys.stdin.read()); d.update(point=sys.argv[1], pinned_core=$core, cpu_governor='$gov', git_commit=subprocess.run(['git','rev-parse','HEAD'],capture_output=True,text=True).stdout.strip(), compiler=subprocess.run(['g++','--version'],capture_output=True,text=True).stdout.splitlines()[0], flags='-std=c++20 -O2 (driver, forward and adjoint headers); MAGRATHEA objects -O3'); print(json.dumps(d, indent=1))"
for s in "${steps[@]}"; do
  case "$s" in
    1) AAD_STUDY_CUDA=0 study/bench/run_perf.sh C-B "${names[@]}" ;;
    2) mkdir -p study/results/perf/C-B-gradient
       pts="B1 1.039 0.307 0.624;B2 1.039 0.47 0.368;B3 1.039 0.10 0.45${MAPS:+;$MAPS}"
       IFS=';' read -ra plist <<< "$pts"
       for p in "${plist[@]}"; do
         set -- $p
         echo "[perf] whole gradient at $1 (M $2, fc $3, fm $4)" >&2
         (cd "$mag" && taskset -c "$core" "$repo/study/tierC/build/infer_B" time "$2" "$3" "$4" 20 3 2>/dev/null) \
           | python3 -c "$meta" "$1" > "study/results/perf/C-B-gradient/$1.json"
       done ;;
    3) mkdir -p study/results/perf/C-B-prof
       taskset -c "$core" study/tierC/build/tierC_prof_B > study/results/perf/C-B-prof/shot_residual_adj.json ;;
    4) mkdir -p study/results/perf/C-B-memory
       for m in evolve mantle core water shot; do taskset -c "$core" study/tierC/build/tierC_memory_B "$m"; done > study/results/perf/C-B-memory/memory.jsonl ;;
    5) STUDY_PERF_CORE="$core" STUDY_PERF_OUT=C-B-baselines study/baselines/tierC/run_baselines.sh ;;
    6) STAGE=B STUDY_PERF_CORE="$core" study/bench/run_repeats_tierC.sh 5 ;;
  esac
done
echo "[perf] Stage B steps ${steps[*]} done (governor $gov, core $core)" >&2
