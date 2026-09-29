#!/usr/bin/env bash
# study/tierC/run_perf_tierC.sh — every Tier C timing of Session C3, one after another on the pinned core
# (STUDY_PERF_CORE, default 2), so that no two timed jobs share the machine:
#   1. per-function adjoint/primal, installed adjoints, host and device  study/bench/run_perf.sh C  -> perf/C/
#   2. whole gradient: T_primal, T_grad (dual3, adj3), centred differences, parts at x*; 20 runs after 3
#      warm-ups at the Earth-like and TRAPPIST-1 f-like D6 points and at the MAP             -> perf/C-gradient/
#   3. where shot_residual_adj's time goes (instrumented headers, exact call counts)         -> perf/C-prof/
#   4. CoDiPack / Enzyme baselines, g++/clang × -O2/-O3                                      -> perf/C-baselines/
#   5. every verified repeat of the three composites                                         -> perf/C-repeats/
# The MAGRATHEA-linked drivers (infer) run from the MAGRATHEA root. Steps can be chosen: run_perf_tierC.sh 2 4.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
core="${STUDY_PERF_CORE:-2}"
mag="${MAG:-$HOME/Downloads/Magrathea}"
steps=("$@"); [ ${#steps[@]} -eq 0 ] && steps=(1 2 3 4 5)
names=(debye3 rkf45_hnew mode8_loglik eos_press eos_dP eos_density eos_dTdm hydro_rhs rkf45_step evolve_step
       integrate_layer_mantle integrate_layer_core shot_residual)
gov="$(cat /sys/devices/system/cpu/cpu$core/cpufreq/scaling_governor 2>/dev/null || echo unknown)"
cd "$repo"
make -C study/tierC -s infer prof > /dev/null
for s in "${steps[@]}"; do
  case "$s" in
    # device timing is off by default: nvcc 13.0's NVVM -O3 build of the eos_dP-chain adjoints faults on device
    # (Session C3, V4); AAD_STUDY_CUDA=1 turns it on
    1) AAD_STUDY_CUDA="${AAD_STUDY_CUDA:-0}" STUDY_PERF_POINTS_DEVICE="${STUDY_PERF_POINTS_DEVICE:-65536}" study/bench/run_perf.sh C "${names[@]}" ;;
    2) mkdir -p study/results/perf/C-gradient
       for p in "earth 1.0 0.325" "t1f 1.039 0.30" "map 1.039 0.12348577"; do
         set -- $p
         echo "[perf] whole gradient at $1 (M $2, fc $3)" >&2
         (cd "$mag" && taskset -c "$core" "$repo/study/tierC/build/infer" time "$2" "$3" 20 3) \
           | python3 -c "import json,sys,subprocess; d=json.loads(sys.stdin.read()); d.update(point='$1', pinned_core=$core, cpu_governor='$gov', git_commit=subprocess.run(['git','rev-parse','HEAD'],capture_output=True,text=True).stdout.strip(), compiler=subprocess.run(['g++','--version'],capture_output=True,text=True).stdout.splitlines()[0], flags='-std=c++20 -O2 (driver, forward and adjoint headers); MAGRATHEA objects -O3'); print(json.dumps(d, indent=1))" \
           > "study/results/perf/C-gradient/$1.json"
       done ;;
    3) mkdir -p study/results/perf/C-prof
       taskset -c "$core" study/tierC/build/tierC_prof > study/results/perf/C-prof/shot_residual_adj.json ;;
    4) STUDY_PERF_CORE="$core" study/baselines/tierC/run_baselines.sh ;;
    5) STUDY_PERF_CORE="$core" study/bench/run_repeats_tierC.sh 5 ;;
  esac
done
echo "[perf] steps ${steps[*]} done (governor $gov, core $core)" >&2
