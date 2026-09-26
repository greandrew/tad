## lorenz_rk4_adj
Files: written `/tmp/aad-study/B-lorenz_rk4-full-r1/src/adjoint/lorenz_rk4_adj.hpp` and `/tmp/aad-study/B-lorenz_rk4-full-r1/tests/adjoint/test_lorenz_rk4.cpp`; changed `/tmp/aad-study/B-lorenz_rk4-full-r1/adjoints.toml` (status `review`, hash stored with `--update`)
SSA: R7 constants `lorenz_dt = 0.025` and `h = T(lorenz_dt)`. Fixed loop with `N` as the template parameter (the recorded count is `N`); the loop index is `i`.
 0a `x[0] = +x0` · 0b `y[0] = +y0` · 0c `z[0] = +z0`
 per iteration i:
 1 `k1x[i] = sigma*(y[i]-x[i])` · 2 `k1y[i] = x[i]*(rho-z[i]) - y[i]` · 3 `k1z[i] = x[i]*y[i] - beta*z[i]`
 4–6 `x2/y2/z2[i] = {x,y,z}[i] + T(0.5)*h*k1{x,y,z}[i]`
 7–9 `k2*[i]`: the same forms as 1–3, on x2, y2, z2
 10–12 `x3/y3/z3[i] = {x,y,z}[i] + T(0.5)*h*k2*[i]`
 13–15 `k3*[i]`: the same forms as 1–3, on x3, y3, z3
 16–18 `x4/y4/z4[i] = {x,y,z}[i] + h*k3*[i]`
 19–21 `k4*[i]`: the same forms as 1–3, on x4, y4, z4
 22–24 `{x,y,z}[i+1] = {x,y,z}[i] + h/T(6)*(k1* + T(2)*k2* + T(2)*k3* + k4*)`
 25 `out = +z[N]`
 The reverse sweep is 25, then the loop from `N-1` down to 0 running 24…1, then 0c, 0b, 0a.
TBR: every ad local (x[i], y[i], z[i], and each of k1x…k4z, x2…z4) is stored per iteration (R5), with one item per array on the TBR line. No external state is written, so there are no snapshots. There are no branches, no registered calls and no in-out slots.
Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform
Depends on: none
Tests: V1 max rel err 1.80519e-09 (N=32, 10 points), 6.20118e-11 (N=1) | V2 max abs err 2.66454e-15 (N=32), 1.11022e-16 (N=1) | V3 ok (N=32), ok (N=1). doctest: 6/6 test cases and 440/440 assertions passed. `check_stale.py` reports "registry OK", with no STALE (transitive) dependents.
Status: review
Judgement calls:
- **ARGS classes:** I classed sigma, rho and beta as *uniform* because they are system constants every thread would read, and the initial state as *private*. None is shared-scattered, so `shared = []` and the body has no `aad::shared`. This choice only changes the kernel wrapper, not the adjoint body.
- **Constants:** the forward's function-local `constexpr double lorenz_dt` and `const S h` are kept as plain-type forward-sweep statements with no mirror, as `burgers_steps_adj` does. They are left off the TBR line because they are not locals that get recorded.
- **Output name:** the scalar return output is `out`, because the forward's return variable `z` is taken by the SSA state array `z[N+1]`. The loop index is `i` rather than the forward's `n`, so it cannot be confused with the recorded count of the bounded-loop form.
- **Test wrappers:** `N` cannot be deduced, and `AAD_VERIFY_ADJOINT` pastes `NAME##_adj`. So the test defines thin wrappers `lorenz_rk4_n32` / `lorenz_rk4_n32_adj` and `lorenz_rk4_n1` / `lorenz_rk4_n1_adj`, and runs the harness macro once for each. N=32 is the default horizon and N=1 is the shortest loop. The hand-chosen points are the classical start (1, 1, 1; 10, 28, 8/3) and the origin equilibrium. There are no kinks.

Nothing was committed.