I wrote the adjoint and its test. All three checks pass, and the registry entry is now at `review`. `check_stale.py` reports `registry OK`, with no stale dependents (transitive or otherwise). Nothing was committed.

## lorenz_rk4_adj
Files: written `/tmp/aad-study/B-lorenz_rk4-no-tbr-r0/src/adjoint/lorenz_rk4_adj.hpp`, `/tmp/aad-study/B-lorenz_rk4-no-tbr-r0/tests/adjoint/test_lorenz_rk4.cpp`; changed `/tmp/aad-study/B-lorenz_rk4-no-tbr-r0/adjoints.toml` (entry `lorenz_rk4`: `status = "review"`, `forward_sha256` set by `check_stale.py --update`)
SSA: (fixed loop R5, template trip count N; non-differentiated constants (R7) `constexpr double lorenz_dt = 0.025; const T h = T(lorenz_dt);`, no mirror)
 S1 `x[0] = +x0` · S2 `y[0] = +y0` · S3 `z[0] = +z0`
 loop n = 0 … N-1:
 L1 `k1x[n] = sigma*(y[n]-x[n])` · L2 `k1y[n] = x[n]*(rho-z[n]) - y[n]` · L3 `k1z[n] = x[n]*y[n] - beta*z[n]`
 L4–L6 `x2[n] / y2[n] / z2[n] = {x,y,z}[n] + T(0.5)*h*k1{x,y,z}[n]`
 L7–L9 `k2{x,y,z}[n]` = right-hand side at `(x2[n], y2[n], z2[n])`
 L10–L12 `x3[n] / y3[n] / z3[n] = {x,y,z}[n] + T(0.5)*h*k2{x,y,z}[n]`
 L13–L15 `k3{x,y,z}[n]` = right-hand side at `(x3[n], y3[n], z3[n])`
 L16–L18 `x4[n] / y4[n] / z4[n] = {x,y,z}[n] + h*k3{x,y,z}[n]`
 L19–L21 `k4{x,y,z}[n]` = right-hand side at `(x4[n], y4[n], z4[n])`
 L22–L24 `{x,y,z}[n+1] = {x,y,z}[n] + h/T(6)*(k1 + T(2)*k2 + T(2)*k3 + k4)` (per component)
 S4 `out = +z[N]`
 Reverse sweep: `adj(out)`, then loop n = N-1 … 0 running L24 … L1, then `adj(z[0])`, `adj(y[0])`, `adj(x[0])`. It is a textual mirror with no hand-written adjoint statements and no `ad<T>` copies.
Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform
Depends on: none
Tests: V1 max rel err 8.5053e-10 (N32, 11 points) / 3.73089e-14 (N1, 10 points) | V2 max abs err 1.11022e-15 (N32, condition factor 1) / 2.22045e-16 (N1, condition factor 1) | V3 ok (N32, N1)
Status: review
Judgement calls:
- **ARGS classes:** I classed `sigma`, `rho`, `beta` as *uniform*. They are model constants that every thread reads, and the existing adjoints treat model parameters the same way (`sfe … etaEnergy`, `alpha mu q l`). The initial state `x0, y0, z0` is *private*. If a kernel gives each thread its own parameters, these become private; the adjoint body is the same either way, only the ARGS line and how the kernel wrapper reduces them would change.
- **No `// TBR:` line:** the existing adjoints in the repo carry one, but the canonical "Markers" form in `aad-semantics` says the body is only the ARGS line, the two sweep markers and the statements. I followed the skill, so this adjoint differs from its siblings there.
- **Test macro:** `AAD_VERIFY_ADJOINT` cannot work out the template parameter `N`, so the test calls the harness drivers `v1`/`v2`/`v3` directly with explicit lambdas, as `test_burgers_steps.cpp` does. It covers N = 32 (the documented default, T = 0.8) and N = 1 (one step).
- **Test points:** the forward has no branches or kinks, so no distance-from-kink constraints apply. The domain is the initial state around the attractor with parameters around (10, 28, 8/3). The hand-chosen points are:
  - the classical case from (1, 1, 1);
  - the fixed point at the origin;
  - a sub-critical case with ρ = 0.5 (N = 32 only).