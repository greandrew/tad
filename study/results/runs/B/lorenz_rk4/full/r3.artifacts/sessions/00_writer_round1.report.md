## lorenz_rk4_adj
Files: written `/tmp/aad-study/B-lorenz_rk4-full-r3/src/adjoint/lorenz_rk4_adj.hpp` and `/tmp/aad-study/B-lorenz_rk4-full-r3/tests/adjoint/test_lorenz_rk4.cpp`; changed `/tmp/aad-study/B-lorenz_rk4-full-r3/adjoints.toml` (entry set from `pending` to `review`, hash stored with `--update`).
SSA: Signature is `template <int N, class T> lorenz_rk4_adj(x0, y0, z0, sigma, rho, beta, out)`. `constexpr double lorenz_dt = 0.025;` and `const T h = T(lorenz_dt);` are R7 constants with no mirror.
 1. `x[0] = +x0;` 2. `y[0] = +y0;` 3. `z[0] = +z0;`
 For n = 0…N-1:
 4. `k1x[n] = sigma*(y[n]-x[n])`
 5. `k1y[n] = x[n]*(rho-z[n]) - y[n]`
 6. `k1z[n] = x[n]*y[n] - beta*z[n]`
 7–9. `x2/y2/z2[n] = x/y/z[n] + T(0.5)*h*k1x/k1y/k1z[n]`
 10–12. `k2x/k2y/k2z[n]`: the right-hand side at (x2, y2, z2)
 13–15. `x3/y3/z3[n] = x/y/z[n] + T(0.5)*h*k2x/k2y/k2z[n]`
 16–18. `k3x/k3y/k3z[n]`: the right-hand side at (x3, y3, z3)
 19–21. `x4/y4/z4[n] = x/y/z[n] + h*k3x/k3y/k3z[n]`
 22–24. `k4x/k4y/k4z[n]`: the right-hand side at (x4, y4, z4)
 25–27. `x/y/z[n+1] = x/y/z[n] + h/T(6)*(k1 + T(2)*k2 + T(2)*k3 + k4)` for each component
 28. `out = +z[N];`
 The reverse sweep is: `adj(out)`, then the loop from n = N-1 down to 0 running statements 27…4, then `adj(z[0])`, `adj(y[0])`, `adj(x[0])`. Each reverse statement has the same text as its forward statement.
TBR: `lorenz_dt` and `h` are R7 constants. `x[n]`, `y[n]`, `z[n]` and all 21 stage locals per step are stored per step (fixed loop, R5); each array element is its own SSA local, so every value is still live when the reverse sweep reads it. No external state is written, so no snapshots are needed. No branches and no composite calls.
Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform
Depends on: none (`shared = []`)
Tests (ran N = 32 and N = 1; each has 8 random points plus 2 hand points: (1,1,1,10,28,8/3) and the fixed point at the origin):
 V1 max rel err 8.5053e-10 (N32), 3.73089e-14 (N1) | V2 max abs err 1.11022e-15 (N32), 2.22045e-16 (N1), condition factor 1 | V3 ok (N32), ok (N1)
 440/440 assertions passed. `check_stale.py` reports "registry OK" and no stale transitive dependents.
Status: review
Judgement calls:
- **sigma, rho and beta are classed as uniform, not private.** I assumed they are one set of physical constants that every trajectory in a batch shares. The forward's signature doesn't say this. The adjoint body is the same either way (no `aad::shared`, `shared = []`); the choice only changes what the kernel wrapper would sum up. If a caller gives each thread its own parameters, these three should be private.
- **The test calls the drivers directly instead of `AAD_VERIFY_ADJOINT`.** The trip count `N` is a template parameter with no default, so the one-line macro can't instantiate it. The test calls `aad::verify::v1/v2/v3` with lambdas for `lorenz_rk4<32>` / `lorenz_rk4<1>`, as `test_burgers_steps.cpp` does. N = 32 is the value the forward's docs describe; N = 1 is the smallest case.
- **The step size `lorenz_dt` is declared inside the forward sweep.** It stays a local `constexpr double` wrapped as `T(lorenz_dt)`, the same way `burgers_steps_adj` handles its constant, so the expression text matches the forward's `S(lorenz_dt)`.