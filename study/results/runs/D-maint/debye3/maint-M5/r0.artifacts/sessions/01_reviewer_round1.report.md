## Review: debye3_adj — APPROVE (the adjoint is correct; the forward it mirrors has a bug that must be fixed first)

**Blocking issue in the forward: it no longer matches GSL.** `src/forward/tierC/debye3.hpp:82` loops `for (int i = nexp; i >= 2; i--)`, but GSL's `gsl_sf_debye_3` loops `i > 0`. As written, the forward drops the k=1 term, which is the largest one: the result is about 25% wrong at x=5. The function's own doc at line 22 says the sum runs k=1…n, so the code also contradicts its comment. I ran `primal_debye3` and it **fails 40 of 390 assertions** (3 of 3 test cases), all in the 4 < x < 35.35 region. The adjoint tests can't catch this because V1–V3 only check the adjoint against the forward, not the forward against GSL. My APPROVE means only that `debye3_adj` is an exact adjoint of the forward as it stands. The function isn't done until the forward line is changed to `i > 0` and the adjoint is re-derived. After that fix the loop runs n = nexp ≤ 177 times, so the arrays need no resizing.

Independent SSA/TBR agree: yes (no differences). Before opening the adjoint I worked out:
- **Arguments:** `x` is the only input and is private; the output is the scalar return.
- **Five regions:** NaN for x<0, series, Chebyshev, exp-sum, and the asymptotic/tail forms (counted as one region in my notes).
- **Chebyshev region:** straight-line code where every value is assigned once, so nothing needs storing; `d16` is a plain constant.
- **Exp-sum region:** `nexp` comes from a value test and must be recorded once from `x.v`, with a cap of 177. `sum` and `xk` change every iteration, so the reverse sweep needs each iteration's old `sum`, `xk_inv` and `rk`, plus `ex`. `rk` doesn't depend on `x`, so it can be a plain `T` array.
- **Math functions:** only `exp`, which has a row in `partials.md` with no kink note.
- **Kinks:** x_series, 4, x_expsum and xcut, plus the `nexp` jumps at xcut/m.

The adjoint's TBR block agrees with all of this: b0–b4 are recorded from `x.v` and the loop stores `xk`, `xkinv`, `sm`, `sum` and `rk` per iteration.

Rules: R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **R3:** each region's reverse sweep is its forward sweep in reverse order with identical expressions. In the loop, the forward does `xkinv`, `sm`, `sum[k+1]`, `rk`, `xk[k+1]`; the reverse does `xk[k+1]`, `sum[k+1]`, `sm[k]`, `xkinv[k]` (`rk` is a plain constant, so it has no reverse step). After the loop the reverse does `sum[0]`, `xk[0]`, `ex`.
- **R5:** `n = nexp - 1` is recorded once, the cap is `nexp_max = 177`, and the reverse loop runs `n-1…0` with no exit test.
- **R8/R9:** grepping for a bare `ad<T>` on a right-hand side found only int/constexpr lines. There are no `atomic`, `__shfl`, `__sync` or `#if` tokens, and the registry's `shared` list is empty.
- **Format:** the body is the TBR line, the ARGS line, the forward sweep and the reverse sweep, nothing else. The TBR line is a single line naming only locals. The ARGS line is `x private` and correctly leaves out `out`.

Tests (run by me, Release build):
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. Each region has its own domain, and every V1 point is at least 10h from each region boundary (I rechecked the h values). The `nexp` jump at xcut/100 changes the value by only about e^-700, which is negligible. There are no index arguments, so no aliasing case is needed.
- **V1** max relative error: 2.4e-15 (series), 2.0e-12 (Chebyshev), 1.6e-9 (exp-sum), 1.8e-12 (asymptotic), 5.6e-20 (tail).
- **V2** max absolute error ≤ 3.3e-16 in every region, condition factor 1.
- **V3** ok in all 5 regions.
- `adjoint_debye3` Passed, and `check_stale.py` reports "registry OK".
- `primal_debye3` **Failed**, for the reason given above.

Findings:
1. `src/forward/tierC/debye3.hpp:82` (outside the adjoint rules: the forward has drifted from GSL and fails its golden-value test). Fix: change `i >= 2` to `i > 0` (matching GSL), then run `/derive-adjoint src/forward/tierC/debye3.hpp::debye3`. In the new adjoint `n = nexp`. Re-review `eos_press` and `eos_dP`, which depend on `debye3`, once the forward hash changes.

Summary for reviewer_notes: Exact mirror of the forward as written: b0–b4 recorded, Chebyshev chain in SSA, exp-sum loop capped at 177 with `n` recorded and per-iteration storage, `rk` a plain T array. R1–R9 and TBR/ARGS format clean; V1 ≤ 1.6e-9, V2 ≤ 3.3e-16, V3 ok in all 5 regions. But the forward's loop `i >= 2` (GSL uses `i > 0`) drops the k=1 term and primal_debye3 fails 40 assertions: fix the forward and re-derive before treating this as done.