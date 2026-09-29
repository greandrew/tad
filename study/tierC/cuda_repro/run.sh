#!/usr/bin/env bash
# study/tierC/cuda_repro/run.sh — build and run repro_eos_dP.cu for every leaf placement and NVVM level.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; repo="$(cd "$here/../../.." && pwd)"; cd "$repo"
nvcc="${CUDACXX:-/usr/local/cuda-13.0/bin/nvcc}"; tmp="$(mktemp -d)"
for opt in "" "-Xcicc -O2" "-Xcicc -O1" "-Xcicc -O0" "-G"; do
  for var in 1 2 3 4; do
    "$nvcc" -std=c++20 -O2 $opt -arch=native --fmad=false --expt-relaxed-constexpr -DAAD_HAVE_CUDA=1 -DAAD_CUDA_FMAD=0 \
      -DWRT=0 -DVAR=$var -Iinclude -I. -x cu "$here/repro_eos_dP.cu" -o "$tmp/r" 2> /dev/null
    echo "nvcc ${opt:-(default)} VAR $var: $("$tmp/r" | tr '\n' ' ')"
  done
done
"$nvcc" --version | tail -2; rm -r "$tmp"
