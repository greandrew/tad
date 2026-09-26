## lorenz_rk4_adj
Files: written `/tmp/aad-study/B-lorenz_rk4-full-r1/src/adjoint/lorenz_rk4_adj.hpp`, `/tmp/aad-study/B-lorenz_rk4-full-r1/tests/adjoint/test_lorenz_rk4.cpp`; changed `/tmp/aad-study/B-lorenz_rk4-full-r1/adjoints.toml` (status `pending` to `review`, hash set by `check_stale.py --update lorenz_rk4` to `6eda1b438f72…`)
SSA:
1 `constexpr double lorenz_dt = 0.025` (R7)
2 `h = T(lorenz_dt)` (R7)
3 `x[0] = +x0`
4 `y[0] = +y0`
5 `z[0] = +z0`
Loop `n = 0..N-1`:
6 `k1x[n] = sigma*(y[n]-x[n])`
7 `k1y[n] = x[n]*(rho-z[n])-y[n]`
8 `k1z[n] = x[n]*y[n]-beta*z[n]`
9–11 `x2/y2/z2[n] = x/y/z[n] + T(0.5)*h*k1*[n]`
12–14 `k2x/k2y/k2z[n]` (stage 2)
15–17 `x3/y3/z3[n] = x/y/z[n] + T(0.5)*h*k2*[n]`
18–20 `k3*[n]` (stage 3)
21–23 `x4/y4/z4[n] = x/y/z[n] + h*k3*[n]`
24–26 `k4*[n]` (stage 4)
27–29 `x/y/z[n+1] = x/y/z[n] + h/T(6)*(k1*[n] + T(2)*k2*[n] + T(2)*k3*[n] + k4*[n])`
After the loop:
30 `out = +z[N]`
Reverse: 30, then a loop `n = N-1..0` running 29 down to 6, then 5, 4, 3.
TBR: `lorenz_dt` and `h` are plain R7 constants and are not differentiated. `x[n]`, `y[n]`, `z[n]` are stored per iteration (R5). All 21 stage values `k1x[n]…k4z[n]` and `x2[n]…z4[n]` are stored per iteration (R5), each listed as its own item. Every partial reads only same-iteration stored locals or inputs, each assigned once, so all are live at the reverse position. There is no external state and no snapshots were needed.
Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform (registry `shared = []`)
Depends on: none
Tests: V1 max rel err 5.5595e-08 (13 points) | V2 max abs err 1.42109e-14 | V3 ok (3/3 test cases, 286/286 assertions passed)
Status: review
Judgement calls:
- **`sigma`, `rho`, `beta` classed as uniform, not private.** They are Lorenz model parameters shared by an ensemble of trajectories, following the `sf_substeps` precedent (`sfe`, `epsReheat` and similar are uniform). The adjoint body is the same either way; only the kernel wrapper's reduction differs.
- **The test drives `v1/v2/v3` through explicit lambdas instead of `AAD_VERIFY_ADJOINT`.** The macro cannot pass the non-deducible `int N` template argument, so the lambdas fix `N = 32` (the documented default). This follows the `test_gmm_log_wishart.cpp` precedent.
- **`constexpr double lorenz_dt = 0.025;` is repeated in the adjoint's forward sweep** rather than included from the forward header, because it is local to the forward function body.
- **V1 max rel err is 5.6e-8, higher than other entries.** This is FD truncation on a chaotic trajectory. It is still more than 10x under the 1e-6 tolerance, and V2 confirms the adjoint.

`check_stale.py` reports "registry OK" with no STALE (transitive) dependents; the other 5 Tier B entries are still pending. Nothing was committed.