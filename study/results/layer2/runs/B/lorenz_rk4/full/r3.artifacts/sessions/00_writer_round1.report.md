## lorenz_rk4_adj
Files: written `/tmp/aad-study/B-lorenz_rk4-full-r3/src/adjoint/lorenz_rk4_adj.hpp` and `/tmp/aad-study/B-lorenz_rk4-full-r3/tests/adjoint/test_lorenz_rk4.cpp`; changed the `lorenz_rk4` entry in `/tmp/aad-study/B-lorenz_rk4-full-r3/adjoints.toml` (`pending` → `review`, hash set by `check_stale.py --update lorenz_rk4` to `6eda1b438f72…`)
SSA:
1. `constexpr double lorenz_dt = 0.025` (R7)
2. `const T h = T(lorenz_dt)` (R7)
3. `x[0] = +x0`
4. `y[0] = +y0`
5. `z[0] = +z0`
- Fixed loop, `n = 0 … N-1` (R5):
  - 6–8: `k1x[n] = sigma*(y[n]-x[n])`, `k1y[n] = x[n]*(rho-z[n]) - y[n]`, `k1z[n] = x[n]*y[n] - beta*z[n]`
  - 9–11: `x2/y2/z2[n] = x/y/z[n] + T(0.5)*h*k1x/k1y/k1z[n]`
  - 12–14: `k2x/k2y/k2z[n]` (same forms as 6–8, over `x2/y2/z2[n]`)
  - 15–17: `x3/y3/z3[n] = x/y/z[n] + T(0.5)*h*k2x/k2y/k2z[n]`
  - 18–20: `k3x/k3y/k3z[n]` (over `x3/y3/z3[n]`)
  - 21–23: `x4/y4/z4[n] = x/y/z[n] + h*k3x/k3y/k3z[n]`
  - 24–26: `k4x/k4y/k4z[n]` (over `x4/y4/z4[n]`)
  - 27–29: `x/y/z[n+1] = x/y/z[n] + h/T(6)*(k1 + T(2)*k2 + T(2)*k3 + k4)` (per component)
30. `out = +z[N]`
- Reverse sweep: `adj(out)`, then the loop `n = N-1 … 0` running statements 29 → 6, then `adj(z[0]) = +z0`, `adj(y[0]) = +y0`, `adj(x[0]) = +x0`.
TBR: `lorenz_dt` and `h` are R7 constants. `x[n]`, `y[n]`, `z[n]` and all 21 per-step stage locals (`k1x[n]` … `k4z[n]`) are stored per step (R5), so each is live and unchanged at its reverse position. No external state is written, so no snapshot is needed.
Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform
Depends on: none
Tests: V1 max rel err 1.58991e-09 (N32, 12 points), 5.81821e-11 (N1, 10 points) | V2 max abs err 2.66454e-15 (N32), 1.52656e-16 (N1) | V3 ok (N32), ok (N1). ctest `adjoint_lorenz_rk4`: 3/3 test cases passed. `python3 tools/check_stale.py`: `registry OK`, no `STALE (transitive)` dependents.
Status: review
Judgement calls:
- `sigma`, `rho` and `beta` are classified uniform, because they are model parameters that every trajectory reads. The forward's docs only say "differentiated". This affects only the ARGS line and how the kernel wrapper reduces them; the adjoint body is the same either way. If a device kernel instead gives each thread its own parameters, they become private.
- The test calls the harness drivers `aad::verify::v1/v2/v3` directly with lambdas over `lorenz_rk4<N>` and `lorenz_rk4_adj<N>`. `AAD_VERIFY_ADJOINT` calls `NAME(x...)` and cannot supply the template `N`. The `burgers_steps` test does the same. No tolerance is restated.
- The test covers two instantiations: the documented `N = 32` and the smallest, `N = 1`. The function has no branches or kinks, so the hand-chosen points are regime points only: the classical (1,1,1; 10, 28, 8/3), the origin equilibrium, a sub-critical rho = 0.5 (outside the random domain), and a negative initial state.
- The array declarations and the constexpr sit after `// ---- forward sweep ----`, as in `burgers_steps_adj`. Both files carry a short header comment above `#pragma once`, as the other adjoints and tests do.

Nothing was committed.