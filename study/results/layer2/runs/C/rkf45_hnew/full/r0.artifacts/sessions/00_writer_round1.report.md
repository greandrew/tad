## rkf45_hnew_adj
Files: written `/tmp/aad-study/C-rkf45_hnew-full-r0/src/adjoint/rkf45_hnew_adj.hpp` and `/tmp/aad-study/C-rkf45_hnew-full-r0/tests/adjoint/test_rkf45_hnew.cpp`; changed `/tmp/aad-study/C-rkf45_hnew-full-r0/adjoints.toml` (entry `rkf45_hnew`: `status = "review"`; `forward_sha256` set by `check_stale.py --update`, now `376606efeebe…`).
SSA:
1–4. `eps_abs, safety, dbl_min, ord`: the forward's function-local constexpr scalars, kept as plain R7 locals (same as `roe_flux_adj`)
5–7. `D_k = eps_rel * aad::abs(y[k]) + T(eps_abs)` for k = 0, 1, 2
8–10. `r_k = aad::abs(err[k]) / aad::abs(D_k)`
11. `rmax = aad::max(aad::max(aad::max(T(dbl_min), r0), r1), r2)`
12. `const bool b1 = (rmax.v > T(1.1))`
13. `const bool b2 = (rmax.v < T(0.5))`
14. [b1] `r = T(safety) / aad::pow(rmax, T(1.0 / ord))`
15. [b1] `out = aad::max(r, T(0.2)) * h`
16. [!b1 && b2] `r = T(safety) / aad::pow(rmax, T(1.0 / (ord + 1.0)))`
17. [!b1 && b2] `out = aad::max(aad::min(r, T(5.0)), T(1.0)) * h`
18. [else] `out = +h`

Reverse sweep: the `if (b1) / else if (b2) / else` chain mirrored as blocks, then statements 11 → 5 with `adj()` on the left-hand side.
TBR: All locals are SSA and still hold their values when the reverse sweep reads them. `b1` and `b2` are each recorded once from `rmax.v` (R4). `r` is live in whichever arm assigned it. No external state is written (`y` and `err` are read-only inputs), so no snapshot is needed. There are no loops. `abs`/`min`/`max` are library selects, so they need no recorded bool.
Args: h: private, y: private, err: private (`eps_rel` is R7 and gets no accumulation; `out` is the seeded return value and is not listed). Registry `shared = []`.
Depends on: none
Tests: all passed (ctest `adjoint_rkf45_hnew` Passed). There are 6 cases with a fixed `eps_rel` each: decrease, decrease clipped, unchanged, increase, increase clipped, and tight eps_rel = 1e-10.
- **V1 max rel err:** 1.31e-9 (decrease), 9.17e-13 (decrease clipped), 0 (unchanged), 1.08e-10 (increase), 4.28e-11 (increase clipped), 1.32e-10 (tight eps_rel)
- **V2 max abs err:** 1.19e-7, 6.94e-18, 0, 2.91e-11, 5.96e-8, 9.54e-7 (same case order). These are absolute errors. They all passed the harness's `1e-12·scale` check, because `scale` here is very large: `∂out/∂err ~ h/D` with `D ~ 1e-6…1e-10`.
- **V3:** ok in all 6 cases
Status: review
Judgement calls:
1. The forward has two block-scoped locals both named `r`. In the adjoint they are one `aad::ad<T> r;` declared ahead of the branch. It is assigned once in the b1 arm and once in the b2 arm, and is neither assigned nor read in the third arm, as in the forward. A strict reading of R1 ("assigned once on every path") could flag this; a header comment explains it.
2. The forward's early returns became one `if (b1) {…} else if (b2) {…} else { out = +h; }` chain. `b2` is recorded up front next to `b1`, following the `llsq_term_adj` precedent. It gives the same result as the forward, because `b2` is only read when `b1` is false and both are computed from the same `rmax.v`.
3. The test uses exact-threshold V2/V3 points (`rmax == 1.1` and `rmax == 0.5`). They are built at run time by a ulp search (`err_on_ratio`) so the forward's own division lands exactly on the threshold, and a `REQUIRE` checks that the search succeeded.
4. `y_i == 0` is exercised only by V2/V3 points. With the domain-scaled V1 step, a hand-picked V1 point at small `y`/`err` would use an FD step comparable to the value itself and would cross a threshold.

`check_stale.py` reports "registry OK" with no `STALE (transitive)` dependents. The dependents `evolve_step` and `integrate_layer` are still `pending`. Nothing was committed.