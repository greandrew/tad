## hydro_rhs_adj
The adjoint is written, V1, V2 and V3 pass on all 18 cases, and it is registered at `status = "review"`. Nothing was committed. `check_stale.py` reports `registry OK` with no STALE (transitive) dependents, only the four existing PENDING entries: rkf45_step, evolve_step, integrate_layer, shot_residual.

Files:
- written: `/tmp/aad-study/C-hydro_rhs-full-r3/src/adjoint/hydro_rhs_adj.hpp`
- written: `/tmp/aad-study/C-hydro_rhs-full-r3/tests/adjoint/test_hydro_rhs.cpp`
- changed: `/tmp/aad-study/C-hydro_rhs-full-r3/adjoints.toml` (`depends_on`, `status = "review"`, hash set with `--update`)

SSA:
1. `pi` (constexpr, R7)
2. `G` (constexpr, R7)
3. `rho = eos_density(y[1].v, y[2].v, rho_guess.v, phase)` (composite; mirror is `eos_density_adj`)
4. `b0 = (dir > 0)` (recorded once, R4)
- b0 arm:
  5. `dydx[0] = T(1) / (T(4 * pi) * (y[0] * y[0]) * rho)`
  6. `dydx[1] = T(-G) * x / (T(4 * pi) * aad::pow(y[0], T(4)))`
  7. `dydx[2] = eos_dTdm(x.v, y[0].v, rho.v, y[2].v, phase)` (composite; mirror is `eos_dTdm_adj(x, y[0], rho, y[2], phase, dydx[2])`)
- !b0 arm:
  8. `dydx[0] = T(-1) / (…)`
  9. `dydx[1] = T(G) * (Mtot - x) / (…)`
  10. `xm = Mtot - x`
  11. `dT = eos_dTdm(xm.v, y[0].v, rho.v, y[2].v, phase)` (composite)
  12. `dydx[2] = -dT`
13. `out = +rho`

The reverse sweep is this list mirrored, with the same `b0` and the arms mirrored as blocks.

TBR: `pi`, `G` are R7 constants; `rho` (stmt 3) live; `b0` recorded once (R4); `xm` (stmt 10) live; `dT` (stmt 11) live. There are no loops and no external state to snapshot. `dydx` is a pure-output array, so it is not on the TBR line.

Args: x: private, y: private, Mtot: private, rho_guess: private, dydx: private (`shared = []`)

Depends on: eos_density, eos_dTdm

Tests (ctest `adjoint_hydro_rhs`, 12318/12318 assertions):
- **V1:** max rel err 3.92e-08 (PPv, dir +1). Every case is between 6.4e-10 and 3.9e-08.
- **V2:** max abs err 2.10e+22 (Fe liquid below P0, dir +1). This number is absolute and looks large only because the test reports the outputs in rescaled units (see judgement call 3). Every case passed its bound of `max(1e-12, 10·d)·scale`. Condition factors were mostly 1; the highest were 731.6 (Brg dir −1), 86.8 and 51.5 (Fo) and 12.1 (Brg dir +1).
- **V3:** ok on all 18 cases.

Status: review

Judgement calls:
1. **`eos_dTdm` argument `Mtot - x`.** For dir ≤ 0 I made this argument the SSA local `xm` and the call's value the local `dT`, then negated it into `dydx[2]`, because `g_adj` needs an `ad<T>` lvalue. For dir > 0, `eos_dTdm` writes the output slot `dydx[2]` directly, and `eos_dTdm_adj` consumes that slot's seed.
2. **Return value.** The forward's local `rho` stays an SSA local and is returned through `out = +rho` (R8). `xm` and `dT` are declared before the branch and assigned only in the dir ≤ 0 arm, following the `dP0`/`dP1` precedent in `eos_dTdm_adj`.
3. **Test output units.** The test uses the `_io` drivers with 10 flat slots (6 inputs, plus the 3 `dydx` slots and the density as pure outputs); `dir` and `phase` are fixed per case. Each output is rescaled by an exact power of two per case, as `test_eos_dTdm.cpp` does, so that `|K·y|/D_i ≥ 1`. Without this, the cgs outputs (about 1e-29 to 1e-14) would make V1 and V2 vacuous. Inputs are not rescaled.
4. **Test cases.** The P/T/rho_guess domains and points are taken from `test_eos_density.cpp` for all 7 phases, with both directions each, plus the phase 1 below_P0 domain. Two Fe hcp "centre" cases cover the r < 1 arm of `eos_dTdm`: V1 at r = 0.5, and V2/V3 at r = 1 − 1e-7 and at r = 1 exactly. The dir −1 V2/V3 points add x = Mtot. The dir −1 centre case pairs planetary masses with r < 1 cm, which is not physical but is mathematically valid.