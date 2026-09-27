## hydro_rhs_adj
I wrote the adjoint and its test and registered it at `review`. V1, V2 and V3 pass on all 17 cases, and `check_stale.py` reports `registry OK` with no STALE (transitive) dependents. Nothing was committed.

Files:
- written: `/tmp/aad-study/C-hydro_rhs-full-r0/src/adjoint/hydro_rhs_adj.hpp`
- written: `/tmp/aad-study/C-hydro_rhs-full-r0/tests/adjoint/test_hydro_rhs.cpp`
- changed: `/tmp/aad-study/C-hydro_rhs-full-r0/adjoints.toml` (hydro_rhs: `depends_on`, `status = "review"`, hash set by `--update`)

SSA:
1. `pi = 3.14159265359` (R7 constexpr)
2. `G = 6.67384E-8` (R7 constexpr)
3. `rho = eos_density(y[1].v, y[2].v, rho_guess.v, phase)` (composite call → `eos_density_adj`)
4. `b1 = (dir > 0)` (R4)
   - if b1:
     - 5. `dydx[0] = T(1) / (T(4 * pi) * (y[0] * y[0]) * rho)`
     - 6. `dydx[1] = T(-G) * x / (T(4 * pi) * aad::pow(y[0], T(4)))`
     - 7. `dydx[2] = eos_dTdm(x.v, y[0].v, rho.v, y[2].v, phase)` (composite call → `eos_dTdm_adj(x, y[0], rho, y[2], phase, dydx[2])`)
   - else:
     - 8. `dydx[0] = T(-1) / (…)`
     - 9. `dydx[1] = T(G) * (Mtot - x) / (…)`
     - 10. `mx = Mtot - x`
     - 11. `dT = eos_dTdm(mx.v, y[0].v, rho.v, y[2].v, phase)` (composite call)
     - 12. `dydx[2] = -dT`
13. `out = +rho` (R8)

The reverse sweep is this list mirrored, with the same `b1`.

TBR: pi (stmt 1) R7 constant; G (stmt 2) R7 constant; rho (stmt 3) live; b1 (stmt 4) recorded once (R4); mx (stmt 10) live; dT (stmt 11) live. Nothing needs storing or snapshotting: `y` is a pure-input array, and `dydx` holds pure output slots that are written once and never read.

Args: x: private, y: private, Mtot: private, rho_guess: private, dydx: private (scalar return `out` not listed). The registry has `shared = []`.

Depends on: eos_density, eos_dTdm

Tests (`ctest -R adjoint_hydro_rhs -V`, 11519/11519 assertions):
- **V1 max rel err:** 3.6e-9 to 2.5e-8 per case. The worst is 2.49e-8 (Fe liquid, both directions).
- **V2 max abs err:** 2.2e12 to 8.1e31. These look large because the outputs are rescaled by up to 2^186, which also inflates the scale in the bound `max(1e-12, 10·d)·scale`. Every case passed that bound. The condition factor was 1 except Fo (1253 in, 1492 out), Wds (5.8 / 15.2) and Brg (4.5 / 8.3).
- **V3:** ok on all 17 cases.

Status: review

Judgement calls:
1. **Output rescaling in the test.** In cgs units the outputs (dr/dm ~ 1e-19, dP/dm ~ 1e-15, dT/dm ~ 1e-25, rho ~ 10) are below the harness's floor of 1, so most checks would pass trivially. The test wrappers multiply them by exact powers of two: 2^160, 2^150, 2^186 (the unit `test_eos_dTdm.cpp` already uses) and 2^96. The seeds get the same factors. This follows the verified `eos_dTdm` test.
2. **Composite result written straight into an output slot.** In the `dir > 0` arm, `eos_dTdm`'s result goes directly into `dydx[2]`, and `eos_dTdm_adj` consumes its seed. In the other arm, the argument `Mtot - x` becomes the SSA local `mx` so the call has an `ad<T>` leaf. The result `dT` is then negated into `dydx[2]`. The text of statement 9 keeps the forward's inline `(Mtot - x)`. `mx` and `dT` are declared ahead of the branch, as `eos_dTdm_adj` does for `dP0`/`dP1`.
3. **pi and G on the TBR line.** They are listed there one by one as R7 constants, as in `eos_dTdm_adj`, which had no format findings.
4. **Centre case only for `dir = +1`.** The case covering eos_dTdm's r < 1 switch runs only inside-out. For `dir = -1`, being near the centre means `Mtot - x ≈ 0`, and a difference quotient on `x` cannot resolve that cancellation.
5. **P, T, rho_guess test points copied from `test_eos_density.cpp`.** The domains and hand points come from there, with the below_P0 case included, so every point converges without NaN. Points exactly on a threshold are in V2/V3 only.