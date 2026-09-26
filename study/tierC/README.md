# Tier C experimenter tools (MAGRATHEA, session C1)

Experimenter-side code for the Tier C extraction (`study/tierC_spec.md`). Everything here is stripped
from blinded snapshots; it reads the pinned MAGRATHEA clone and links GSL. The extracted forward
functions live in `src/forward/tierC/`, their primal regression tests in `tests/primal/test_<name>.cpp`
(ctest `primal_<name>`), and a device primal test in `tests/cuda/test_device_tierC_primal.cu`.

| file | role |
|---|---|
| `Makefile` | builds MAGRATHEA out of tree (unmodified clone → `build/orig`, instrumented copy → `build/gold`) and the three programs below |
| `magrathea_globals.cpp` | the globals MAGRATHEA's `main.cpp` defines (same defaults), so its sources link without `main.cpp` |
| `golden/instrument.py` | makes the instrumented scratch copy `~/Downloads/magrathea_golden` (CRLF → LF, passive hooks: counters `gcount`, sampled dumps of the originals' inputs/outputs when `GOLDEN_DIR` is set) |
| `golden/golden_gen.cpp`, `golden/run_golden.sh` | runs MAGRATHEA at the D6 points (tight and default tolerances) with dumps on, replays sampled evolve states through GSL's rkf45 step and standard control, calls the originals at synthetic points, and the Mode 8 likelihood at 52 points |
| `golden/make_tests.py` | selects rows from the golden data and writes the 11 `tests/primal/test_<name>.cpp` (numbers only) |
| `tierC_check.cpp` | `tierC_check equiv` (whole-model equivalence), `tierC_check q6` (dual through `shot_residual`, implicit dR/dθ), `tierC_counts counts` (brief §8 counts at θ, θ ± h) |

## Build and run

```sh
# 0. sources: MAGRATHEA at 4c560f36d2734f6b63ae5118d4074e0c255b59f0 in ~/Downloads/Magrathea (never modified;
#    only read and compiled out of tree), GSL 2.7.1 installed (headers + libgsl), GSL 2.7.1 source only for reading.
cd study/tierC
python3 golden/instrument.py                 # -> ~/Downloads/magrathea_golden (instrumented copy)
make -j12                                    # build/golden_gen, build/tierC_check, build/tierC_counts
golden/run_golden.sh build/golden_data       # ~75 s; output directory must not exist
python3 golden/make_tests.py build/golden_data   # rewrites tests/primal/test_<11 names>.cpp
cd ~/Downloads/Magrathea       && <repo>/study/tierC/build/tierC_check equiv    # ~55 s
cd ~/Downloads/Magrathea       && <repo>/study/tierC/build/tierC_check q6       # ~45 s
cd ~/Downloads/magrathea_golden && <repo>/study/tierC/build/tierC_counts counts # ~30 s
# repo tests
cmake --build build -j && ctest --test-dir build -R primal_
cmake --build build-cuda -j && ctest --test-dir build-cuda -R cuda_test_device_tierC_primal -V
```

MAGRATHEA opens `./tabulated/` during static initialisation, so the drivers run with the MAGRATHEA
root (or the instrumented copy's root) as working directory; they only read there.

## Reproducibility record (brief §15)

| item | value |
|---|---|
| compiler | g++ (Ubuntu 13.4.0-6ubuntu1~22~ppa2) 13.4.0; nvcc 13.0.88 for the device test |
| flags | MAGRATHEA objects: `-std=c++0x -O3 -Wall` (MAGRATHEA's Makefile); drivers: `-std=c++20 -O3 -Wall -Wextra`; repo: CMake Release `-O3 -DNDEBUG -std=c++20 -Wall -Wextra -Werror`; no `-march` (x86-64 baseline, no FMA contraction on host) |
| GSL | 2.7.1 (`gsl-config --version`), source tarball gsl-2.7.1.tar.gz for the ports |
| MAGRATHEA | 4c560f36d2734f6b63ae5118d4074e0c255b59f0 (2026-09-15) |
| AD tool | this repository (aad, tapeless adjoint; `dual<double>` for tangents), branch Paper_TierC |
| CPU | AMD Ryzen Threadripper 1920X (x86-64, 24 threads); glibc 2.35; Linux 5.15 |
| GPU | NVIDIA GeForce RTX 4090 / RTX 3060 (build-cuda: CMAKE_CUDA_ARCHITECTURES 75) |
| determinism | no randomness in the model; the device test and the golden sampling use fixed seeds / fixed sampling rates |

## Results (2026-09-26)

- Golden comparison on double, every row of the golden data (not only the rows in the tests): debye3
  2106/2106, eos_press 2210, eos_dP_fd 5938, eos_density 2926, eos_dTdm 2595, hydro_rhs 2175, rkf45_step
  886, rkf45_hnew 943, integrate_layer 1232 layers, shot_residual 412 shots, mode8_loglik 52: **all
  bitwise equal** (3 synthetic eos_dP_fd rows excluded: target below the phase minimum pressure, where
  the clamp belongs to eos_density).
- Whole model (`equiv`): 18/18 points bitwise identical in R, Pc, Tc, R_core between MAGRATHEA's own
  fitting_method and Rloop + hybrids on `shot_residual<double>`; the instrumented copy gives the same
  radii bitwise.
- `q6` and `counts`: see `study/tierC_spec.md` §2 (questions 4, 6, 9), D6 and §6.
