## hydro_rhs_adj
Files: written `/tmp/aad-study/C-hydro_rhs-full-r1/src/adjoint/hydro_rhs_adj.hpp` and `/tmp/aad-study/C-hydro_rhs-full-r1/tests/adjoint/test_hydro_rhs.cpp`; changed `/tmp/aad-study/C-hydro_rhs-full-r1/adjoints.toml` (the `hydro_rhs` entry: `depends_on`, `status = "review"`, and the hash via `--update`)
SSA:
1. `pi = 3.14159265359` (constexpr double, R7)
2. `G = 6.67384E-8` (constexpr double, R7)
3. `rho = eos_density(y[1].v, y[2].v, rho_guess.v, phase)` (composite call)
4. `b0 = (dir > 0)` (R4, recorded once)
- b0 arm:
  - 5. `dydx[0] = T(1) / (T(4*pi) * (y[0]*y[0]) * rho)`
  - 6. `dydx[1] = T(-G) * x / (T(4*pi) * pow(y[0], T(4)))`
  - 7. `dydx[2] = eos_dTdm(x.v, y[0].v, rho.v, y[2].v, phase)` (composite call)
- else arm:
  - 8. `dydx[0] = T(-1) / (...)`
  - 9. `dydx[1] = T(G) * (Mtot - x) / (...)`
  - 10. `m2 = Mtot - x`
  - 11. `dT = eos_dTdm(m2.v, y[0].v, rho.v, y[2].v, phase)` (composite call)
  - 12. `dydx[2] = -dT`
13. `out = +rho`

The reverse sweep mirrors this with the same `b0`. `eos_dTdm_adj` and `eos_density_adj` sit at the mirrored positions.
TBR: pi and G are R7 constants. rho (stmt 3), m2 (stmt 10) and dT (stmt 11) are live. b0 (stmt 4) is recorded once. The `dydx[k]` are pure output slots that are written once and never read, so no snapshot is needed. There are no loops and no in-place external state.
Args: x: private, y: private, Mtot: private, rho_guess: private, dydx: private (the return output `out` is not listed). dir and phase are R7 ints.
Depends on: eos_density, eos_dTdm
Tests: all 24 cases pass: 7 phases, plus phase 1 below P0, each run inside-out (dir +1), outside-in (dir −1) and at the centre (dir +1). doctest counts 15618 assertions, all passed.
- V1: max rel err 4.84e-07 (Fe liquid centre). Every other case is between 8.4e-10 and 2.5e-08.
- V2: max abs err ranges from 5.2e5 to 2.3e18. These are absolute values on outputs I rescaled to about 1e29–1e33. The condition factor is 1 in most cases; the largest are 955.7 (Fo out), 662.1 (Fo in), 63.6 (Wds in), 11.9 and 6.4 (Brg in and out), and 2.5 (PPv in). Every point is within the harness bound.
- V3: ok in all 24 cases.
- `check_stale.py` exits 0 ("registry OK"). It reports no STALE (transitive) dependents; the only lines are PENDING for rkf45_step, evolve_step, integrate_layer and shot_residual.
Status: review
Judgement calls:
1. **Composite result goes straight into the output slot.** In the dir > 0 arm, `eos_dTdm`'s result is written directly into `dydx[2]`, mirrored as `eos_dTdm_adj(x, y[0], rho, y[2], phase, dydx[2])`. This matches the forward text. In the other arm, the call's argument `Mtot - x` is hoisted into the SSA local `m2` and the result into `dT`, because the forward negates the call.
2. **Returned density goes through a local.** It is the SSA local `rho` and is written out once as `out = +rho` (R8), which mirrors the forward's `return rho;`.
3. **The `dir` branch is recorded.** It is an R7 int predicate, but it is still recorded in `b0` (R4) so the reverse sweep takes the same arm.
4. **Test harness choice.** The function has four outputs: `dydx[0..2]` and the return value. So the test uses the `_io` drivers with a flattened argument list (the `ring_fractions` precedent), with the output slots marked in-out and ignored on entry.
5. **Output rescaling in the test.** Each output is scaled by an exact power of two (the `eos_dTdm` precedent): 2^170, 2^150, 2^186 and 2^100 in the in/out cases, and 2^60, 2^90, 1 and 2^50 in the centre cases. Without this, the cgs magnitudes (1e-25 to 1e-14) would make V1 and V2 vacuous. Tolerances are untouched.
6. **Test domains and points.** Pressure, temperature and rho_guess domains and points are reused from `test_eos_density.cpp`. The centre cases use r in [0.3, 0.9] so every V1 point stays at least 10h from the r = 1 kink inside `eos_dTdm`. The V2/V3 points include r = 1 − 1e-7 and r = 1 exactly.