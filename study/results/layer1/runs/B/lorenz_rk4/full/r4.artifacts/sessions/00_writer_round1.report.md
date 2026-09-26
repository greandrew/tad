## lorenz_rk4_adj
Files: written `/tmp/aad-study/B-lorenz_rk4-full-r4/src/adjoint/lorenz_rk4_adj.hpp` and `/tmp/aad-study/B-lorenz_rk4-full-r4/tests/adjoint/test_lorenz_rk4.cpp`; changed the `lorenz_rk4` entry in `/tmp/aad-study/B-lorenz_rk4-full-r4/adjoints.toml` (status `pending` → `review`, hash `6eda1b438f72…` recorded by `--update`)
SSA: forward sweep, with each step's loop-carried x/y/z stored as its own element (x[n], y[n], z[n]):
 0a. `x[0] = +x0` · 0b. `y[0] = +y0` · 0c. `z[0] = +z0` (value copies, R8); plain constants `constexpr double lorenz_dt = 0.025; const T h = T(lorenz_dt);` (R7, not mirrored)
 loop `n = 0 … N-1` (template trip count, R5):
 1. `k1x[n] = sigma*(y[n]-x[n])` · 2. `k1y[n] = x[n]*(rho-z[n]) - y[n]` · 3. `k1z[n] = x[n]*y[n] - beta*z[n]`
 4–6. `x2/y2/z2[n] = x/y/z[n] + T(0.5)*h*k1x/k1y/k1z[n]`
 7–9. `k2x/k2y/k2z[n]` = the same formulas as 1–3, applied to x2, y2, z2
 10–12. `x3/y3/z3[n] = x/y/z[n] + T(0.5)*h*k2·[n]`
 13–15. `k3·[n]` = the same formulas, applied to x3, y3, z3
 16–18. `x4/y4/z4[n] = x/y/z[n] + h*k3·[n]`
 19–21. `k4·[n]` = the same formulas, applied to x4, y4, z4
 22–24. `x/y/z[n+1] = x/y/z[n] + h/T(6)*(k1·[n] + T(2)*k2·[n] + T(2)*k3·[n] + k4·[n])`
 25. `out = +z[N]`
 Reverse sweep: 25, then the loop runs `n = N-1 … 0` doing statements 24 → 1, then 0c, 0b, 0a. Each statement has the same text with `adj(...)` on the left.
TBR: there is no external state. h is a plain T that stays live. x[n], y[n], z[n] and all 21 stage locals (k1x … k4z, x2 … z4) are kept for every step (R5), so each reverse statement reads the values its forward statement used. The inputs are never assigned. The TBR line lists each local as its own item on one line.
Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform (`out` is the return output, so it is not listed); `shared = []`
Depends on: none
Tests (`ctest --test-dir build -R adjoint_lorenz_rk4 -V`, 1/1 passed):
 - N=32: V1 max rel err 4.63397e-09 (12 points) | V2 max abs err 4.44089e-15 | V3 ok
 - N=1: V1 max rel err 3.20894e-11 (12 points) | V2 max abs err 1.11022e-16 | V3 ok
 `python3 tools/check_stale.py` reports "registry OK" (exit 0), with no transitive stale entries. Only the other five Tier B functions are listed, as PENDING.
Status: review
Judgement calls:
 - **sigma, rho, beta are "uniform", not "private".** I treated them as shared model parameters, like the calibration parameters in `sf_substeps`. The body and the `shared` list would be the same either way; only the ARGS line changes if a kernel gives each thread its own parameters.
 - **The step size is re-declared in the adjoint.** `lorenz_dt` is a constant declared inside the forward function, so the adjoint can't reuse it. The forward sweep declares `constexpr double lorenz_dt = 0.025; const T h = T(lorenz_dt);` as plain constants (R7, not mirrored), as `gmm_log_wishart` and `llsq_term` do. Both are listed on the TBR line; `lorenz_dt` could be left off, since `gmm_log_wishart` does not list its `constexpr L`.
 - **The test doesn't use the one-line test macro.** The trip count N is a template parameter, and `AAD_VERIFY_ADJOINT` can't build the name `lorenz_rk4<N>_adj`. The test writes out the V1/V2/V3 calls with per-N lambdas instead, following `test_gmm_log_wishart.cpp`. It runs two configurations, N=32 (the default) and N=1, with separately named specs so each gets its own random seed.
 - **One hand-chosen point is outside the random domain.** It is the rho=0.5 point, a non-chaotic case. The finite-difference step still comes from the declared domain, and the function is polynomial, so there are no kinks to stay clear of.