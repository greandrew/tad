## lorenz_rk4_adj
Files: changed `/tmp/aad-study/D-maint-lorenz_rk4-maint-M3-r0/src/adjoint/lorenz_rk4_adj.hpp` and `/tmp/aad-study/D-maint-lorenz_rk4-maint-M3-r0/adjoints.toml` (status and hash). The test `/tmp/aad-study/D-maint-lorenz_rk4-maint-M3-r0/tests/adjoint/test_lorenz_rk4.cpp` is unchanged: same signature and arity, still no branches or kinks, and its domain is still valid.
SSA (fixed loop, N a template parameter; n = 0 … N-1):
 1. `x[0] = +x0`
 2. `y[0] = +y0`
 3. `z[0] = +z0`
 4. `h = T(lorenz_dt)` (plain T, R7)
 5–7. `k1x[n] = sigma*(y[n]-x[n])`, `k1y[n] = x[n]*(rho-z[n]) - y[n]`, `k1z[n] = x[n]*y[n] - beta*z[n]`
 8–10. `x2[n], y2[n], z2[n] = x[n]/y[n]/z[n] + T(0.5)*h*k1·[n]`
 11–13. `k2x[n], k2y[n], k2z[n]` (same shape as 5–7, on x2/y2/z2)
 14–16. `x3[n], y3[n], z3[n] = x[n]/y[n]/z[n] + T(0.5)*h*k2·[n]`
 17–19. `k3x[n], k3y[n], k3z[n]` (on x3/y3/z3)
 20–22. `x4[n], y4[n], z4[n] = x[n]/y[n]/z[n] + h*k3·[n]`
 23–25. `k4x[n], k4y[n], k4z[n]` (on x4/y4/z4)
 26. `x[n+1] = x[n] + h/T(6)*(k1x[n] + T(2)*k2x[n] + T(2)*k3x[n] + k4x[n])`
 27. `y[n+1] = y[n] + h/T(6)*(k1y[n] + T(2)*k2y[n] + T(2)*k3y[n] + k4y[n])`
 28. `dz[n] = T(0.01) * x[n+1] * y[n+1] * h` (new)
 29. `z[n+1] = z[n] + h/T(6)*(k1z[n] + T(2)*k2z[n] + T(2)*k3z[n] + k4z[n]) + dz[n]` (changed: `+ dz[n]`)
 30. `out = +z[N]`
 The reverse sweep mirrors this exactly: `adj(z[n+1])`, `adj(dz[n])`, `adj(y[n+1])`, `adj(x[n+1])`, then stages 25…5, and after the loop `adj(z[0])`, `adj(y[0])`, `adj(x[0])`.
TBR: Everything from before stays as it was: `h` is plain T and live; `x[n]`, `y[n]`, `z[n]` and all 21 stage locals are stored per iteration (R5). Added `dz[n] stored per iteration (R5)`. Its partials need `x[n+1]` and `y[n+1]`, which are stored and never reassigned. `adj(dz[n])` runs before `adj(y[n+1])` and `adj(x[n+1])`, so its contributions reach those adjoints before they are consumed. The forward reads the already-updated `x` and `y` in `dz`; the SSA makes that explicit as `x[n+1]`, `y[n+1]`.
Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform
Depends on: none
Tests: V1 max rel err 6.00623e-07 (N=32), 4.39216e-14 (N=1); B2 points 6.35131e-08 (N=32), 2.5252e-13 (N=1) | V2 max abs err 1.06581e-14 (N=32), 1.11022e-16 (N=1); B2 points 2.22045e-15 (N=32), 5.55112e-17 (N=1); condition factor 1 everywhere | V3 ok (N=32, N=1, both B2 specs). Overall: 9/9 test cases and 1012 assertions passed.
Status: review (`check_stale.py --update lorenz_rk4` gave hash 160c8162764c…; `check_stale.py` then reports "registry OK" with no stale dependents, transitive or otherwise)
Judgement calls:
- In `adjoints.toml` I changed only `status` from `verified` to `review`. The old `verified_at = "2026-09-25"` and `reviewer_notes` describe the version before `dz` was added and are still there. Whoever records the reviewer's verdict should replace or clear them.
- This was a maintenance re-derivation, so I edited the existing adjoint in place and only added the `dz` declaration, statement and mirror. I kept the existing TBR items as they were, including `lorenz_dt constexpr scalar (R7)`, which a reviewer may flag as a format finding since it is not a stored local.