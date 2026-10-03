## lorenz_rk4_adj
Files:
- written: `/tmp/aad-study/B-lorenz_rk4-full-r4/src/adjoint/lorenz_rk4_adj.hpp`
- written: `/tmp/aad-study/B-lorenz_rk4-full-r4/tests/adjoint/test_lorenz_rk4.cpp`
- changed: `/tmp/aad-study/B-lorenz_rk4-full-r4/adjoints.toml` (status set from `pending` to `review`; hash recorded by `--update`)

SSA: The loop runs a fixed N times (R5). The step size `h` is a plain `T` built from the constexpr `lorenz_dt`, is not differentiated (R7) and gets no reverse statement.
1. `x[0] = +x0`
2. `y[0] = +y0`
3. `z[0] = +z0`
4. Then `h = T(lorenz_dt)`, and for i = 0 … N-1:
   - 4 `k1x[i] = sigma*(y[i]-x[i])`
   - 5 `k1y[i] = x[i]*(rho-z[i]) - y[i]`
   - 6 `k1z[i] = x[i]*y[i] - beta*z[i]`
   - 7–9 `x2[i]`, `y2[i]`, `z2[i] = {x,y,z}[i] + T(0.5)*h*k1{x,y,z}[i]`
   - 10–12 `k2x[i]`, `k2y[i]`, `k2z[i]` (same form as 4–6 at x2/y2/z2)
   - 13–15 `x3[i]`, `y3[i]`, `z3[i]` (uses `T(0.5)*h*k2`)
   - 16–18 `k3x[i]`, `k3y[i]`, `k3z[i]`
   - 19–21 `x4[i]`, `y4[i]`, `z4[i] = {x,y,z}[i] + h*k3{x,y,z}[i]`
   - 22–24 `k4x[i]`, `k4y[i]`, `k4z[i]`
   - 25–27 `{x,y,z}[i+1] = {x,y,z}[i] + h/T(6)*(k1 + T(2)*k2 + T(2)*k3 + k4)`
28. `zN = +z[N]`

The reverse sweep is statements 28, then 27 … 4 for i = N-1 … 0, then 3, 2, 1, each with `adj()` on the left-hand side.

TBR:
- `h` is a live plain `T`.
- `x[i]`, `y[i]`, `z[i]` and all 21 stage locals (`k1x[i]` … `k4z[i]`, `x2[i]` … `z4[i]`) are stored per iteration (R5). Each is listed as its own item in the `// TBR:` line.
- No external state is written, so nothing needs a snapshot (R6).
- No branches.

Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform

Depends on: none (`shared = []`)

Tests:
- V1 max rel err: 1.32297e-09 (N32, 12 points), 4.48665e-14 (N1, 11 points)
- V2 max abs err: 2.66454e-15 (N32, condition factor 1), 1.11022e-16 (N1, condition factor 1)
- V3: ok (N32), ok (N1)

Totals: 3/3 test cases and 506/506 assertions passed. The full build is clean under `-Werror`, and `check_stale.py` prints "registry OK", with no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **Parameter classes.** I classed `sigma`, `rho` and `beta` as *uniform*: they are physical parameters one value of which an ensemble of trajectories would share. If a kernel ever gives each thread its own parameter set, they should be *private*. Either way the registry `shared` list stays empty.
2. **The constant `h`.** I kept `h` as a local `const T h = T(lorenz_dt);` with the constexpr declared in the forward sweep, so the expression text matches the forward exactly. I listed `h` in the TBR line as a live plain-`T` local, but did not list the constexpr `lorenz_dt` there.
3. **Loop index.** The loop index is `i`, following the canonical fixed-loop form, rather than the forward's `n`. This avoids confusion with the recorded-count `n` of the bounded-loop form.
4. **Test harness.** Because N is a template parameter, `AAD_VERIFY_ADJOINT` can't be used: `NAME##_adj` cannot paste onto `lorenz_rk4<32>`. The test calls `aad::verify::v1/v2/v3` directly, as `test_burgers_steps.cpp` does. It covers N = 32 (the documented step count) and N = 1 (the smallest instantiation).