## lorenz_rk4_adj
The adjoint passes V1, V2 and V3 at N = 32 and N = 1, and is registered at `review`. `check_stale.py` reports "registry OK", with no STALE (transitive) dependents. Nothing was committed.

Files:
- written: `/tmp/aad-study/B-lorenz_rk4-full-r2/src/adjoint/lorenz_rk4_adj.hpp`
- written: `/tmp/aad-study/B-lorenz_rk4-full-r2/tests/adjoint/test_lorenz_rk4.cpp`
- changed: `/tmp/aad-study/B-lorenz_rk4-full-r2/adjoints.toml` (status `pending` → `review`; hash `6eda1b438f72…` set by `--update`)

SSA (fixed loop, template N; n = 0…N-1; `h = T(lorenz_dt)` is a plain constant, R7):
1. `x[0] = +x0`
2. `y[0] = +y0`
3. `z[0] = +z0`

Loop body:
4. `k1x[n] = sigma*(y[n]-x[n])`
5. `k1y[n] = x[n]*(rho-z[n])-y[n]`
6. `k1z[n] = x[n]*y[n]-beta*z[n]`
7–9. `x2/y2/z2[n] = {x,y,z}[n] + T(0.5)*h*k1{x,y,z}[n]`
10–12. `k2x/k2y/k2z[n]`: same forms as 4–6 on `x2, y2, z2`
13–15. `x3/y3/z3[n] = {x,y,z}[n] + T(0.5)*h*k2{x,y,z}[n]`
16–18. `k3x/k3y/k3z[n]`: same forms on `x3, y3, z3`
19–21. `x4/y4/z4[n] = {x,y,z}[n] + h*k3{x,y,z}[n]`
22–24. `k4x/k4y/k4z[n]`: same forms on `x4, y4, z4`
25–27. `{x,y,z}[n+1] = {x,y,z}[n] + h/T(6)*(k1 + T(2)*k2 + T(2)*k3 + k4)`

After the loop:
28. `out = +z[N]`

Reverse sweep: 28, then the loop from n = N-1 down to 0 with statements 27…4, then 3, 2, 1.

TBR: `x[n]`, `y[n]`, `z[n]` (stmts 1–3, 25–27) and every stage local `k1x[n]`…`k4z[n]` (stmts 4–24) are stored per iteration (R5). No external state is written, so no snapshots are needed. No composite calls, branches or bounded loops.

Args: x0: private, y0: private, z0: private, sigma: uniform, rho: uniform, beta: uniform

Depends on: none (shared = [])

Tests (random domain x0, y0 ∈ [-10,10], z0 ∈ [5,35], σ ∈ [8,12], ρ ∈ [20,32], β ∈ [2,3.5], plus 4 hand points: (1,1,1), the origin equilibrium, the C+ equilibrium, and ρ = 0.5):
V1 max rel err 1.59e-09 (N32) / 5.82e-11 (N1) | V2 max abs err 2.66e-15 (N32) / 1.53e-16 (N1) | V3 ok (N32, N1)

Status: review

Judgement calls:
1. **Uniform parameters:** I classified sigma, rho and beta as *uniform*, treating them as model parameters shared across an ensemble, as sf_substeps does with its physics parameters. The initial state is *private*. This doesn't change the body; it only affects the kernel wrapper's reduction.
2. **TBR line contents:**
   - I left the R7 constants `h` and `lorenz_dt` off the TBR line; the burgers_steps review flagged a listed constant as a format finding.
   - I listed each stage local as its own item; the ode_rk4_step review flagged grouped items.
3. **Loop index:** I kept the forward's name `n` rather than the canonical `i`. It is a fixed loop, so there is no recorded count `n` to confuse it with.
4. **Test drivers:** the test calls `aad::verify::v1/v2/v3` directly with lambdas, like `test_burgers_steps.cpp`. `AAD_VERIFY_ADJOINT` can't be used because `NAME##_adj` can't token-paste `lorenz_rk4<32>`.