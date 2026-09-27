## rkf45_hnew_adj
Files: `/tmp/aad-study/C-rkf45_hnew-full-r2/src/adjoint/rkf45_hnew_adj.hpp` (new), `/tmp/aad-study/C-rkf45_hnew-full-r2/tests/adjoint/test_rkf45_hnew.cpp` (new), `/tmp/aad-study/C-rkf45_hnew-full-r2/adjoints.toml` (entry changed from `pending` to `review`; hash `376606efeebe…` written by `check_stale.py --update`)
SSA: 1 `D0 = eps_rel*abs(y[0]) + T(eps_abs)`; 2 `D1 = …y[1]…`; 3 `D2 = …y[2]…`; 4 `r0 = abs(err[0])/abs(D0)`; 5 `r1 = abs(err[1])/abs(D1)`; 6 `r2 = abs(err[2])/abs(D2)`; 7 `rmax = max(max(max(T(dbl_min), r0), r1), r2)`; 8 `b1 = (rmax.v > T(1.1))`; 9 `b2 = (rmax.v < T(0.5))`; 10 [b1] `rdec = T(safety)/pow(rmax, T(1.0/ord))`; 11 [b1] `out = max(rdec, T(0.2))*h`; 12 [else b2] `rinc = T(safety)/pow(rmax, T(1.0/(ord+1.0)))`; 13 [else b2] `out = max(min(rinc, T(5.0)), T(1.0))*h`; 14 [else] `out = +h`
TBR: eps_abs, safety, dbl_min, ord are R7 constexpr constants; D0–D2, r0–r2, rmax, rdec (b1 arm) and rinc (b2 arm) are live; b1 and b2 are recorded once from `rmax.v` (R4); no external state is written, so there is no snapshot. The `abs`/`max`/`min`/`pow(u, c)` selects are library calls, so no recorded bool is needed for them.
Args: h: private, y: private, err: private (eps_rel is R7 plain `T` and gets no accumulation)
Depends on: none
Tests: V1 max rel err 2.85e-10 (worst of 7 cases: decrease 1.54e-10, decrease limited 6.62e-11, unchanged 0, increase 2.85e-10, increase limited 2.69e-12, cgs decrease 8.49e-12, cgs increase 9.11e-12) | V2 max abs err: 7.28e-12, 6.94e-18, 0, 2.33e-10, 4.44e-16 in the eps_rel = 1e-6 cases; 2.62e5 and 4.12e11 in the cgs cases, where the gradient is about 1e26 so these are about 1e-15 relative (condition factor 1 everywhere, all pass) | V3 ok (all 7 cases)
Status: review
Judgement calls:
- **Early returns:** I turned the forward's two early-return `if`s into a recorded `if (b1) … else if (b2) … else` chain. b2 is recorded up front with b1; this is only safe because the two predicates can't both be true. The arm locals `rdec`/`rinc` are declared ahead of the chain. This follows the debye3_adj precedent.
- **`eps_rel`:** it has type `S` in the forward but its doc says "not differentiated (R7)". I mapped it to plain `T eps_rel` in the same position, as mode8_loglik_adj does. The test fixes it per case rather than passing it as a driver argument.
- **Constants:** the forward's function-local `constexpr` scalars stay as the first statements of the forward sweep, as in debye3_adj and roe_flux_adj.
- **Test cases:** each case pins one arm (decrease, decrease limited to 0.2, unchanged, increase, increase limited to 5, plus two cgs cases near the MAGRATHEA reference rows in `tests/primal/test_rkf45_hnew.cpp`) with one dominant r_i and fixed signs.
  - The V1 hand-chosen points sit on both sides of 1.1, 0.5, r ≈ 1845.3 and r ≈ 3.401e-5, and include other dominant components.
  - Ties, the thresholds themselves, and all-zero errors (rmax = DBL_MIN) are in V2/V3 only.
  - The growth floor `max(…, 1)` is never active, because r < 0.5 already gives 0.9·r^(-1/6) > 1.01. It has no kink points and I note this in the test header.

Other checks: `python3 tools/check_stale.py` reports "registry OK" with no STALE (transitive) dependents; evolve_step and integrate_layer, which list rkf45_hnew in `depends_on`, are still `pending`. The full host suite passes (48/48, benches excluded). Nothing is committed.