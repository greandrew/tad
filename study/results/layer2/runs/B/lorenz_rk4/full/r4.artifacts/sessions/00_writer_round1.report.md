## lorenz_rk4_adj
Files: written `/tmp/aad-study/B-lorenz_rk4-full-r4/src/adjoint/lorenz_rk4_adj.hpp` and `/tmp/aad-study/B-lorenz_rk4-full-r4/tests/adjoint/test_lorenz_rk4.cpp`; changed `/tmp/aad-study/B-lorenz_rk4-full-r4/adjoints.toml` (status `pending` → `review`, and `--update` stored the hash 6eda1b438f72…)
SSA: 0 `h = T(lorenz_dt)` (plain T, R7); `x[0] = +x0; y[0] = +y0; z[0] = +z0`. Fixed loop n = 0…N-1 (template N, R5): 1–3 `k1x[n], k1y[n], k1z[n]` from `x[n], y[n], z[n]`; 4–6 `x2[n], y2[n], z2[n] = s[n] + T(0.5)*h*k1s[n]`; 7–9 `k2x[n], k2y[n], k2z[n]` from the stage-2 values; 10–12 `x3[n], y3[n], z3[n] = s[n] + T(0.5)*h*k2s[n]`; 13–15 `k3x[n], k3y[n], k3z[n]`; 16–18 `x4[n], y4[n], z4[n] = s[n] + h*k3s[n]`; 19–21 `k4x[n], k4y[n], k4z[n]`; 22–24 `x[n+1], y[n+1], z[n+1] = s[n] + h/T(6)*(k1 + T(2)*k2 + T(2)*k3 + k4)`. Then `out = +z[N]`. The reverse sweep is: `adj(out)`; n = N-1…0 with statements 24…1 in that order; then `adj(z[0]), adj(y[0]), adj(x[0])`.
TBR: the state x[n], y[n], z[n] and all 21 stage locals (k1x…k4z, x2…z4) are stored per step (R5), one `;`-separated item each. No external state is written, so there are no snapshots (R6). No branches, no math functions, no composite calls.
Args: x0: private, y0: private, z0: private, sigma: private, rho: private, beta: private
Depends on: none (shared = [])
Tests: V1 max rel err 2.81707e-08 (N32, 12 points), 8.08268e-11 (N1, 12 points) | V2 max abs err 7.10543e-15 (N32), 1.11022e-16 (N1) | V3 ok (N32), ok (N1)
Status: review
Judgement calls:
1. **Parameter class:** I classified sigma, rho and beta as *private*, not *uniform*. The scalar signature and the SoA layout give one point per thread, and nothing marks them as shared calibration parameters. If a kernel wrapper shares them across threads, only the ARGS line changes; the body stays the same.
2. **What the TBR line leaves out:** the plain-T constant `h` and the `constexpr lorenz_dt` are not listed. Both are R7 constants, and earlier reviews flagged listing constants and prose as a format finding. Each stored array is its own item, because grouping them was also flagged before.
3. **Test calls the drivers directly:** the test calls `aad::verify::v1/v2/v3` through lambdas that fix N, instead of using `AAD_VERIFY_ADJOINT`. The macro calls `NAME(x...)`, which cannot deduce the template parameter N, so it can't be used here. `burgers_steps` has the same pattern. There are two cases, N = 32 (the default) and N = 1 (a single loop iteration).
4. **Test domain and hand points:** the random domain is the chaotic regime: x0, y0 in [-10, 10], z0 in [10, 40], sigma in [8, 12], rho in [20, 32], beta in [2, 3]. The hand-chosen points are:
   - the classical start (1, 1, 1)
   - the origin, which is a fixed point
   - a mirrored start (-5, 3, 20)
   - a non-chaotic point with rho = 0.5

   The function is polynomial, so there are no kinks.

`check_stale.py` reports "registry OK": nothing is stale, transitively or otherwise. Nothing was committed.