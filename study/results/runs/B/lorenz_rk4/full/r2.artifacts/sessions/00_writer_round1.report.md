## lorenz_rk4_adj
Files: written `/tmp/aad-study/B-lorenz_rk4-full-r2/src/adjoint/lorenz_rk4_adj.hpp` and `/tmp/aad-study/B-lorenz_rk4-full-r2/tests/adjoint/test_lorenz_rk4.cpp`; changed `/tmp/aad-study/B-lorenz_rk4-full-r2/adjoints.toml` (entry set to `status = "review"`, hash recorded with `check_stale.py --update lorenz_rk4` as `6eda1b43…`).
SSA: the step size `h = T(lorenz_dt)` is a constant (R7, plain `T`), so it has no reverse statement. Fixed loop, template trip count `N`, `n = 0 … N-1`.
 1. `x[0] = +x0`
 2. `y[0] = +y0`
 3. `z[0] = +z0`
 4. `k1x[n] = sigma*(y[n]-x[n])`
 5. `k1y[n] = x[n]*(rho-z[n]) - y[n]`
 6. `k1z[n] = x[n]*y[n] - beta*z[n]`
 7–9. `x2[n], y2[n], z2[n] = {x,y,z}[n] + T(0.5)*h*k1{x,y,z}[n]`
 10–12. `k2x/k2y/k2z[n]`: statements 4–6 applied to `x2, y2, z2`
 13–15. `x3[n], y3[n], z3[n] = {x,y,z}[n] + T(0.5)*h*k2{x,y,z}[n]`
 16–18. `k3x/k3y/k3z[n]`: statements 4–6 applied to `x3, y3, z3`
 19–21. `x4[n], y4[n], z4[n] = {x,y,z}[n] + h*k3{x,y,z}[n]`
 22–24. `k4x/k4y/k4z[n]`: statements 4–6 applied to `x4, y4, z4`
 25–27. `{x,y,z}[n+1] = {x,y,z}[n] + h/T(6)*(k1 + T(2)*k2 + T(2)*k3 + k4)`, componentwise
 28. `out = +z[N]`
 The reverse sweep runs 28, then the loop `n = N-1 … 0` with statements 27…4, then 3, 2, 1. Every reverse statement is `adj(…)` with the same expression text as its forward statement.
TBR: the forward state `x, y, z` is overwritten locals, so it is renamed per step: `x[n]`, `y[n]` and `z[n]` are stored per iteration (R5). All 21 stage locals (`k1x`…`k4z`, `x2`…`z4`) are also stored per iteration, one array element per step (R5). The TBR line lists each one as its own item. Nothing external is written, so there are no snapshots (R6). There are no branches and no calls to other registered functions.
Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform
Depends on: none
Tests:
- V1 max rel err: 9.78e-10 (N=32, 12 points), 5.00e-14 (N=1)
- V2 max abs err: 1.11e-15 (N=32, condition factor 1), 1.11e-16 (N=1)
- V3: ok (N=32), ok (N=1)
- doctest: 3/3 cases, 560/560 assertions passed.
- `check_stale.py`: "registry OK", with no STALE (transitive) dependents.
Status: review
Judgement calls:
- `sigma`, `rho` and `beta` are classed *uniform* rather than *private*. I read them as model parameters shared by an ensemble of trajectories, with each thread owning its own initial state `x0, y0, z0`. If a device caller gives each thread its own parameters, they should be *private*. The adjoint body is the same either way (`shared = []`).
- The test calls the `v1/v2/v3` drivers with explicit lambdas instead of `AAD_VERIFY_ADJOINT`, because that macro cannot pass the template trip count `N`. This follows `test_burgers_steps.cpp`. It covers N=32 (the documented default) and N=1 (a single loop iteration). The hand-chosen points are the classical case, the origin equilibrium, the C+ equilibrium and a point with negative initial x0 and y0. V2/V3 also get an all-zero point. The function is polynomial, so it has no kinks.
- The loop index keeps the forward's name `n` rather than the canonical `i`. That matches the forward text and `burgers_steps_adj`.

Nothing is committed.