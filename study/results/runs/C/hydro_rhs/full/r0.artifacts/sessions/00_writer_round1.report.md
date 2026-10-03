## hydro_rhs_adj
Files: written `/tmp/aad-study/C-hydro_rhs-full-r0/src/adjoint/hydro_rhs_adj.hpp` and `/tmp/aad-study/C-hydro_rhs-full-r0/tests/adjoint/test_hydro_rhs.cpp`; changed `/tmp/aad-study/C-hydro_rhs-full-r0/adjoints.toml` (the hydro_rhs entry)
SSA:
1. `rho = eos_density(y[1].v, y[2].v, rho_guess.v, phase)` (composite; mirrored by `eos_density_adj(y[1], y[2], rho_guess, phase, rho)`, the last statement of the reverse sweep)
2. `const bool b1 = (dir > 0)` (R4)
   - b1 arm:
     3. `dydx[0] = T(1) / (T(4 * pi) * (y[0] * y[0]) * rho)`
     4. `dydx[1] = T(-G) * x / (T(4 * pi) * aad::pow(y[0], T(4)))`
     5. `dydx[2] = eos_dTdm(x.v, y[0].v, rho.v, y[2].v, phase)` (composite; mirrored by `eos_dTdm_adj(x, y[0], rho, y[2], phase, dydx[2])`)
   - else arm:
     6. `dydx[0] = T(-1) / (T(4 * pi) * (y[0] * y[0]) * rho)`
     7. `dydx[1] = T(G) * (Mtot - x) / (T(4 * pi) * aad::pow(y[0], T(4)))`
     8. `menc = Mtot - x`
     9. `dTdm = eos_dTdm(menc.v, y[0].v, rho.v, y[2].v, phase)` (composite; mirrored by `eos_dTdm_adj(menc, y[0], rho, y[2], phase, dTdm)`)
     10. `dydx[2] = -dTdm`
11. `out = +rho`

TBR: `rho` (stmt 1) is live. `b1` (stmt 2) is recorded once from `dir` and is live (R4). `menc` (stmt 8) and `dTdm` (stmt 9) are live on the !b1 arm. No external state is written, so there are no snapshots. `y` is pure input; `dydx` slots are written once and never read.
Args: x: private, y: private, Mtot: private, rho_guess: private, dydx: private (`dir` and `phase` are R7 ints; `out` is the return output, so it is not listed)
Depends on: eos_density, eos_dTdm
Tests: V1 max rel err 6.60034e-09 | V2 max abs err 0.25 | V3 ok
- All 3 test cases and all 50,560 assertions pass (`ctest -R adjoint_hydro_rhs -V`).
- Coverage: 16 (P, T, rho_guess) cases, run for both `dir = +1` and `dir = −1` (32 io runs). The cases cover all 12 phases, with Ice VI and VII each split into cold (T ≤ 299 K) and hot (T ≥ 301 K); they also include the Fe hcp supplied-guess case and the Fe liquid below-P0 case.
- V1 is 6.6e-9 in every case, which looks like finite-difference truncation of the x/r⁴ term at the r = 0.5 hand point.
- V2's 0.25 is an absolute error from the all-outputs run, whose scale is about 1e14 because dydx[1] dominates. The per-output runs give: dydx0 ≤ 4.4e-16, dydx1 ≤ 0.25 (scale about 1e13–1e14), dydx2 ≤ 1.2e-10, rho ≤ 1.1e-19. The condition factor is 1 everywhere, so the bound is 1e-12·scale.
- V3 is ok on all 32 all-outputs runs and all 128 per-output runs (160 total).
Status: review
- I ran `check_stale.py --update hydro_rhs`, and `check_stale.py` then reports "registry OK".
- There are no STALE (transitive) dependents. rkf45_step, evolve_step, integrate_layer and shot_residual are still `pending`.
- Not committed.
Judgement calls:
1. The outside-in arm uses `Mtot - x` twice. For the eos_dTdm argument I made it the SSA local `menc`, which a composite call needs because it takes a value. In the dydx[1] statement I kept the forward's text `(Mtot - x)` as written, so that statement mirrors the source exactly rather than reading `menc`.
2. Inside-out, eos_dTdm's result goes straight into the output slot `dydx[2]` (with `eos_dTdm_adj(..., dydx[2])` in the reverse sweep), without an intermediate local. This follows the `df[0] = eos_dP(...)` precedent.
3. I classed `Mtot` as private, because the forward's doc says "all arguments private". If a kernel shares one planet mass across threads it would be uniform instead. The adjoint body is the same either way; only the kernel wrapper would change.
4. The TBR line leaves out the constants `pi` and `G` and the dydx output slots. That follows eos_dTdm_adj and the earlier format findings on roe_flux and ba_reproj.
5. Test design:
   - All four outputs are flattened into an `io_spec<10>`, as in ring_fractions.
   - dydx[1] is about 1e9 times dydx[2] at any (x, r), so an all-outputs V2 cannot see the smaller outputs. I therefore also run V2 and V3 on each output alone with the scalar driver, seeding only that output and leaving the others at zero seed.
   - The x and r domains ([1e20, 1e21] g and [1.5, 3] cm) use eos_dTdm's test scale. I added a realistic point (x = 2e27, r = 4e8), eos_dTdm's r < 1 centre switch at r = 0.5 (V1 point), and r = 1 exactly (V2/V3 only).