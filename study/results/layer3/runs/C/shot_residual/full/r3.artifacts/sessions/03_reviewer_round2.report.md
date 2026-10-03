## Review: shot_residual_adj — REJECT

**Why:** the adjoint body follows every rule, but the test run fails on a reachable branch. At the two bex points (inside-out pressure reaches P0 before the fitting mass), the adjoint returns NaN for Pc, Tc, M and fc while the forward tangent is finite. The fix most likely belongs in `integrate_layer_adj`, not in this file.

Two shell commands were blocked because they needed approval: a `cd` followed by a relative-path grep, and running the test binary directly. I used absolute paths and `ctest` instead, so nothing was skipped.

**Independent SSA/TBR agree:** yes. My step-1 SSA list, recorded branches (bfit, bg, bml, bex, bco, bex2), control ints, plain-T `ctl` values and "no storage or snapshots" conclusion all match the adjoint. rho1 and rho_surf are only used for failure checks, so they are correctly plain T with no reverse statement. The signature, `AAD_HOST` and the ARGS line (Rp, Pc, Tc, M, fc, F private) match. The registry has `shared = []` and nothing is wrapped. The math functions used (min, cbrt, pow(u,c), and abs in a predicate only) all have rows in `partials.md`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a (only fixed element-wise loops) · R6 n/a · R7 ok · R8 ok · R9 ok
- **Early returns:** they become a recorded guard chain ok1…ok13, mirrored block by block in reverse order. On failure paths F gets `T(NAN)` and the reverse sweep mirrors it.
- **Dead-adjoint locals:** the `ad<T>` locals rg_c, rg_i0, rg_i1, rg_o1, yo[1], yo[2] and rs_o0 exist only because the callee adjoints take `ad<T>&`. `integrate_layer_adj` does the same and was approved.
- **R8 grep:** every hit has a plain `T` or `double` right-hand side.

**Tests (my run, 343 s):**
- **Test file:** it includes `verify.hpp` with no shot_residual-specific edits, and states no tolerance of its own (`c.tol` is the forward's `ode_tol`).
- **Domains:** each case stays on one side of the fc = 0.2 kink and of the 0.2 ± 1e-4 fit-shift window. The ≥10h rule holds (fc h ≈ 1.2e-6). The liquid core (ph_c = 1) is now covered.
- **Aliasing case:** n/a, no index parameters.

| | earth | fit shift | small core | liquid core |
|---|---|---|---|---|
| V1 max rel err | 8.1e-7 ✓ | 5.8e-7 ✓ | 7.8e-7 ✓ | 8.1e-7 ✓ |
| V2 | **FAIL** at points 10, 11 | 7.1e-15 ✓ | 7.5e-15 ✓ | 1.7e-14 ✓ |
| V3 | **FAIL** at points 10, 11 | ok | ok | ok |

- **Failing values:** at point 10 (Pc/5 of the root) ⟨ȳ,ẏ⟩ = −6340 but ⟨x̄,ẋ⟩ = NaN. At point 11 (Pc/20) ⟨ȳ,ẏ⟩ = −1.6e8 but ⟨x̄,ẋ⟩ = NaN.
- **Which adjoints are NaN:** V3 shows x̄ = NaN for Pc, Tc, M and fc. Rp, which only feeds the outside-in branch, stays finite. The adjoint's output values agree with the forward.
- **Outside-in extrapolation (bex2):** its V2/V3 points (8, 9) pass.
- **Registry check:** `check_stale.py` reports the entry as not stale, only as still `failed`.

**Findings:**
1. **V2/V3 fail at a reachable branch** (`tests/adjoint/test_shot_residual.cpp:62-63`, earth points 10–11; path through `src/adjoint/shot_residual_adj.hpp:178-247` and `:392-438`).
   - At these points the inside-out chain gives NaN input adjoints.
   - The bex reverse statements (`:394-398`) have finite partials at the finite forward values: cbrt of a positive ratio, pow(u, 4) with u > 0, and Mlast_i − Mprev2 ≠ 0.
   - So the NaN most likely enters in a callee adjoint on the inside-out path that stops at P ≤ P_stop. The best candidate is `integrate_layer_adj`: its own registry notes say the P_stop arm was "checked by inspection only, no test points". A plausible cause, not yet confirmed, is a zero seed times an infinite or NaN partial at the last grid point, such as its final density.
   - **Fix:** add an `integrate_layer` test point with dir = +1 where P reaches P_stop before m_end. Fix `integrate_layer_adj` through `/derive-adjoint`, re-review it, then rerun this test with points 10–11 kept. If the NaN persists after that, look at `eos_density_adj` at the low-pressure clamp.
2. **Minor, not blocking** (`src/adjoint/shot_residual_adj.hpp:148`): `double mmol, V0, gamma0, beta, gammainf` are non-constexpr `double` locals rather than `T`. They copy the forward's own `double` constants and are always used wrapped in `T(...)`, so this is fine with T = double. Making them `T` would be cleaner.

**Summary for reviewer_notes:** Body passes R1–R9, SSA/TBR/ARGS agree; V1 ≤ 8.1e-7 on 4 cases incl. liquid core, but V2/V3 fail at the reachable inside-out extrapolation points (earth 10–11: x̄ = NaN for Pc, Tc, M, fc with finite tangent), most likely from integrate_layer_adj's untested P_stop exit — fix and test integrate_layer first, then rerun.