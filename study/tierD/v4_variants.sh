#!/usr/bin/env bash
# study/tierD/v4_variants.sh [variant ...]   (Tier D2 device check, study/tierD_plan.md §3d; free)
#
# V4 (DESIGN §9) for every D2 adjoint: for each variant, an export of the commit the records were taken from with
# the variant's six Tier B adjoints in place of the installed ones, built as tests/cuda/test_device_tierB.cu on both
# CUDA configurations (--fmad=false: the gate; default contraction under the condition factor c). The test gives
# every thread its own block of slots, so it checks device = host for each adjoint; it cannot contend a
# shared-scattered argument, so the aad::shared classification is reported by the static check
# (study/tierD/device_check.py), not decided here. Logs: study/results/tierD/v4/<variant>.<fmad|nofmad>.log
set -uo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
variants=${*:-no-tbr no-rules no-skills bare}
nvcc=${CUDACXX:-/usr/local/cuda-13.0/bin/nvcc}
out="$here/study/results/tierD/v4"; mkdir -p "$out"
fns="roe_flux burgers_steps lorenz_rk4 stencil_inplace libor_pathwise piecewise_mix"
for v in $variants; do
  rec="$here/study/results/runs/B/roe_flux/$v/r0.json"
  commit=$(python3 -c "import json;print(json.load(open('$rec'))['git_commit'])")
  work=/tmp/aad-study/v4-$v; rm -rf "$work"; mkdir -p "$work"
  git -C "$here" archive "$commit" | tar -x -C "$work"; rm -rf "$work/study"
  for f in $fns; do cp "$here/study/results/runs/B/$f/$v/r0.artifacts/${f}_adj.hpp" "$work/src/adjoint/"; done
  for cfg in nofmad fmad; do
    flag=$([ $cfg = nofmad ] && echo OFF || echo ON)
    log="$out/$v.$cfg.log"
    { echo "variant $v, commit $commit, AAD_CUDA_FMAD=$flag"; sha256sum "$work"/src/adjoint/{roe_flux,burgers_steps,lorenz_rk4,stencil_inplace,libor_pathwise,piecewise_mix}_adj.hpp; } > "$log"
    cmake -S "$work" -B "$work/build-$cfg" -DCMAKE_BUILD_TYPE=Release -DAAD_BENCH=OFF -DAAD_CUDA=ON \
          -DCMAKE_CUDA_COMPILER="$nvcc" -DAAD_CUDA_FMAD=$flag >> "$log" 2>&1 &&
    cmake --build "$work/build-$cfg" -j --target cuda_test_device_tierB >> "$log" 2>&1 &&
    ctest --test-dir "$work/build-$cfg" -R cuda_test_device_tierB -V >> "$log" 2>&1
    echo "[v4] $v $cfg exit $?" | tee -a "$log"
  done
  rm -rf "$work"
done
