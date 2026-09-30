## hydro_rhs_adj
Files: written `/tmp/aad-study/C-hydro_rhs-full-r2/src/adjoint/hydro_rhs_adj.hpp` and `/tmp/aad-study/C-hydro_rhs-full-r2/tests/adjoint/test_hydro_rhs.cpp`; changed `/tmp/aad-study/C-hydro_rhs-full-r2/adjoints.toml` (the `hydro_rhs` entry: `depends_on`, `status = "review"`, and the hash set by `--update`, 34c4de174a78…)

SSA:
1. `pi = 3.14159265359` (R7 constexpr double)
2. `G = 6.67384E-8` (R7 constexpr double)
3. `rho = eos_density(y[1].v, y[2].v, rho_guess.v, phase)`, a composite call (reverse: `eos_density_adj(y[1], y[2], rho_guess, phase, rho)`)
4. `b0 = (dir > 0)` (R4)
- `b0` arm:
  - 5. `dydx[0] = T(1) / (T(4 * pi) * (y[0] * y[0]) * rho)`
  - 6. `dydx[1] = T(-G) * x / (T(4 * pi) * aad::pow(y[0], T(4)))`
  - 7. `dydx[2] = eos_dTdm(x.v, y[0].v, rho.v, y[2].v, phase)` (composite; reverse: `eos_dTdm_adj(x, y[0], rho, y[2], phase, dydx[2])`)
- `!b0` arm:
  - 8. `dydx[0] = T(-1) / (T(4 * pi) * (y[0] * y[0]) * rho)`
  - 9. `dydx[1] = T(G) * (Mtot - x) / (T(4 * pi) * aad::pow(y[0], T(4)))`
  - 10. `mx = Mtot - x`
  - 11. `dTm = eos_dTdm(mx.v, y[0].v, rho.v, y[2].v, phase)` (composite; reverse: `eos_dTdm_adj(mx, y[0], rho, y[2], phase, dTm)`)
  - 12. `dydx[2] = -dTm`
13. `out = +rho` (R8 value copy of the return value)

The reverse sweep is this list mirrored. The branch uses the same `b0`, and each arm's statements run in reverse order.

TBR: `pi` and `G` are R7 constants. `rho` (stmt 3) is live. `b0` (stmt 4) is recorded once from `dir` (R4). `mx` and `dTm` (stmts 10–11) are live on the `dir <= 0` arm. `dydx[0..2]` are pure output slots, written once and never read, so they need no snapshot. There are no loops and no in-place external state. The two-line `// TBR:` / `// ARGS:` block is in the file.

Args: x: private, y: private, Mtot: private, rho_guess: private, dydx: private. `dir` and `phase` are R7 and receive nothing; the returned `out` is not listed.

Depends on: eos_density, eos_dTdm (both `verified`)

Tests: V1 max rel err 3.4e-09 … 2.5e-08 (worst 2.49036e-08, Fe liquid) | V2 max abs err 5.96e-08 … 2.04e+17 (worst 2.04069e+17, Fo out, condition factor 1489.56) | V3 ok on all 16 cases. 10644/10644 assertions passed.
- The V2 absolute errors are in rescaled output units, where the scale is about 1e28 or more (see judgement call 1). Every point passed the harness bound `max(1e-12, 10·d)·scale`.
- The condition factors above 1 (up to 1490, Fo) come from the rounding of `eos_density`'s Newton tangent, which the harness measures itself.
- `python3 tools/check_stale.py` reports "registry OK", with no STALE or STALE (transitive) entries. The only PENDING entries are rkf45_step, evolve_step, integrate_layer and shot_residual.

Status: review

Judgement calls:
1. **Test harness adaptation.** The forward returns a value and also writes a 3-element output array, and neither driver takes that shape directly.
   - I used the `_io` drivers on a flat list of 10 arguments, following the `test_roe_flux.cpp` precedent. Arguments x, r, P, T, Mtot and rho_guess are pure inputs; dydx0–2 and the returned density are masked in-out slots that are written once.
   - In cgs units the outputs are about 1e-20 to 1e-25, which would make every harness scale vacuous. The wrappers therefore rescale each output by an exact power of two, following the `test_eos_dTdm.cpp` precedent: 2^160, 2^148 and 2^190 for dydx, and 2^40 for rho so that ∂ρ/∂P is checked relatively. The centre cases use 2^10, 2^30 and 2^100 for dydx. Inputs are not rescaled.
2. **The `dir > 0` branch.** It is decided by an R7 `int`, not a `.v` value. I still recorded it once in `b0` (R4); it has no kink.
3. **Call argument `Mtot - x`.** The forward passes it straight into `eos_dTdm`, so I made it the SSA local `mx` for the composite call. Statement 9 keeps the forward's own expression text `(Mtot - x)` rather than reusing `mx`.
4. **`dir = +1` call result.** The result of the `eos_dTdm` call goes straight into the output slot `dydx[2]` rather than through a local. `eos_dTdm_adj` then consumes that slot's seed at the mirrored position.
5. **Test points.** The planetary cases reuse `test_eos_density.cpp`'s (P, T, rho_guess) domains and hand points for each phase, for both `dir` values. I added two "centre" cases (phase 0, r in [0.1, 0.9]) to exercise `eos_dTdm`'s r < 1 arm; r = 1 − 1e-7 and r = 1 appear only in the V2/V3 points.