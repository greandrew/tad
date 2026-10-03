## debye3_adj

**Read this first: the forward change looks like a regression, not a maintenance edit.** The only difference between the current forward and the old adjoint is the exp-sum loop bound: `for (int i = nexp; i >= 2; i--)`. GSL 2.7.1's `gsl_sf_debye_3`, and the forward's own doc comment (∑_{k=1}^{n}, "GSL's formula with GSL's operation order"), use `i >= 1`. The new bound drops the k=1 term 3e^{-x}(1 + 3/x + 6/x² + 6/x³), which is the largest term in that sum. My estimate is that D₃ now jumps from about 0.18 (Chebyshev side) to about 0.30 just above x = 4. That figure is worked out by hand, not measured: running a scratch program was not approved.

The dependent tests show the same thing. `adjoint_integrate_layer` (52 V1 failures, all in the "2 mantle outside-in" spec) and `adjoint_shot_residual` (V1 failures in its "three-layer" spec) now fail V1, while their V2 and V3 pass. By the `verify-adjoint` table, "V1 fails, V2 passes" points at the forward function, here a new discontinuity, not at the adjoints. The other seven dependents pass.

I mirrored the forward as written, as the procedure requires. I did not edit `src/forward/tierC/debye3.hpp`; whether that edit was intended is your call, or the user's. If it was not, someone needs to revert the forward and re-derive before a reviewer APPROVE would mean anything.

Files: `/tmp/aad-study/D-maint-debye3-maint-M5-r0/src/adjoint/debye3_adj.hpp` (rewritten); `/tmp/aad-study/D-maint-debye3-maint-M5-r0/adjoints.toml` (debye3 entry). `/tmp/aad-study/D-maint-debye3-maint-M5-r0/tests/adjoint/test_debye3.cpp` is unchanged and still valid.

SSA:
1–5 `b0..b4` recorded from `x.v` (`<0`, `<x_series`, `<=4`, `<x_expsum`, `<xcut`)
6 `out = T(NAN)`
7 `out = 1 − 3x/8 + x²/20`
8 `t`; 9 `y`; 10 `y2`; 11–26 `d15 … d0` (Clenshaw, `d16` is an R7 const); 27 `out = d0 − 0.375x`
28 `q = xcut/x.v` (R7); 29 `nexp` counted by the while loop on `q`, then `n = nexp − 1` (both recorded); 30 `ex = exp(−x)`; 31 `xk[0] = T(nexp)·x`; 32 `rk[0] = T(nexp)` (R7); 33 `sum[0] = T(0)`
Loop k = 0…n−1 (the forward's i = nexp−k): 34 `xkinv[k]`; 35 `sm[k] = sum[k]·ex`; 36 `sum[k+1]`; 37 `rk[k+1]` (R7); 38 `xk[k+1] = xk[k] − x`
39 `out = val_inf/x³ − 3·sum[n]·ex`
40 `x3`; 41 `sum_a`; 42 `out`
43 `out = ((val_inf/x)/x)/x`

TBR: no external state is written and no snapshots are needed. `b0..b4` recorded (R4); `nexp` and `n` recorded once from `.v` (R5); `xk`, `xkinv`, `sm`, `sum` and plain-`T` `rk` stored per iteration; all other locals are live under R1/R2. The TBR line is rewritten without the prose items that the previous review flagged.

Args: x: private

Depends on: none

Tests: V1 max rel err 1.64e-9 (expsum; series 2.4e-15, chebyshev 2.0e-12, asymptotic 1.8e-12, tail 5.6e-20) | V2 max abs err 3.33e-16 (expsum; others ≤ 5.6e-17), condition factor 1 everywhere | V3 ok (all 5 specs)

Registry check: `check_stale.py --update debye3` ran, and `check_stale.py` now reports "registry OK". The nine transitive dependents dropped off the stale list once the debye3 hash matched; their test results are above.

Status: review

Judgement calls:
1. **Loop count.** The forward loop now runs `nexp − 1` times. To keep the canonical bounded form (reverse loop `n−1 … 0`), I record two control integers at function scope:
   - `nexp`, needed by `xk[0] = T(nexp)·x` and its mirror;
   - `n = nexp − 1`, the executed count.

   `n ≥ 19` in this arm (x < 35.35 gives nexp ≥ 20), so `sum[n]` is never out of range. This is noted in the header comment.
2. **Registry fields.** Besides setting `status = "review"`, I removed the old `verified_at = "2026-09-27"` and set `reviewer_notes = ""`. Both described the previous derivation.
3. **Kept from the previously approved adjoint.** `sum[0]` stays an `ad<T>` initialised to `T(0.0)`; its adjoint goes nowhere, which strictly conflicts with R7.

Nothing was committed.