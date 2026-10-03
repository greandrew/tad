## rkf45_hnew_adj
Files: written `/tmp/aad-study/C-rkf45_hnew-full-r1/src/adjoint/rkf45_hnew_adj.hpp` and `/tmp/aad-study/C-rkf45_hnew-full-r1/tests/adjoint/test_rkf45_hnew.cpp`; changed `/tmp/aad-study/C-rkf45_hnew-full-r1/adjoints.toml` (entry `rkf45_hnew`: `status = "review"`, hash recorded with `--update`, `depends_on = []`, `shared = []`, no `profile` because the forward is `AAD_HD`)
SSA:
1. `D0 = eps_rel * abs(y[0]) + T(eps_abs)`
2. `D1 = eps_rel * abs(y[1]) + T(eps_abs)`
3. `D2 = eps_rel * abs(y[2]) + T(eps_abs)`
4. `r0 = abs(err[0]) / abs(D0)`
5. `r1 = abs(err[1]) / abs(D1)`
6. `r2 = abs(err[2]) / abs(D2)`
7. `rmax = max(max(max(T(dbl_min), r0), r1), r2)`; then `b1 = (rmax.v > T(1.1))` and `b2 = (rmax.v < T(0.5))`, each recorded once
8. `[b1] r = T(safety) / pow(rmax, T(1.0 / ord))` | `[else if b2] r = T(safety) / pow(rmax, T(1.0 / (ord + 1.0)))`
9. `[b1] out = max(r, T(0.2)) * h` | `[else if b2] out = max(min(r, T(5.0)), T(1.0)) * h` | `[else] out = +h`

The reverse sweep is statements 9 down to 1 with `adj()` on the left-hand side and the same `b1`/`b2` chain.
TBR: eps_abs, safety, dbl_min and ord are R7 constexpr constants. D0, D1, D2, r0, r1, r2, rmax and r are SSA locals and stay live. b1 and b2 are recorded once from `rmax.v` (R4). There are no loops and no external state, so nothing needs a snapshot or storage.
Args: h private, y private, err private. `eps_rel` is R7 (plain `T`, same position) and gets no accumulation.
Depends on: none
Tests: V1 max rel err 3.2e-11 (decrease) / 5.6e-16 (decrease clipped) / 2.1e-11 (hold) / 2.2e-10 (increase) / 2.7e-12 (increase clipped) / 1.4e-11 (abs tol) | V2 max abs err 3.05e-5 / 1.4e-17 / 4.7e-10 / 1.9e-6 / 6.1e-5 / 6.25e-2 (condition factor 1 everywhere except abs tol at 92.8) | V3 ok on all six specs. doctest: 3/3 cases, 1562/1562 assertions.
Status: review
Judgement calls:
- **Order of the two tests.** The forward is two sequential `if (…) return` tests. I wrote them as one `if (b1) … else if (b2) … else` chain and record `b2` before the chain, even when `b1` is true. The chain only reads `b2` when `b1` is false, so this matches the forward; `eos_press_adj` uses the same pattern.
- **One `r` for both arms.** Each arm of the forward declares its own local `r`. The adjoint uses a single `aad::ad<T> r;` declared before the chain, which is assigned at most once on any path (R1).
- **Test layout.** `eps_rel` is R7, so it is fixed per case in wrapper lambdas, as in `test_llsq_term`. There are six specs: decrease, decrease clipped (`eps_rel` = 1e-6), hold, increase, increase clipped, and one where the absolute tolerance dominates. Each spec's domain keeps every random point well inside one arm.
- **A V1 failure fixed by moving test points.** The first run failed one V1 check in the increase case (rel err 1.7e-4 at err0 = −6e-15; V2 passed there). It was not a kink. V1's step is floored by the domain size (2e-11), which made it a 2% step on 6e-15. I moved the two points on either side of the `min(r, 5)` kink into their own "increase clipped" spec, whose domain is the same size as those points. No tolerance was touched.
- **abs tol V2 absolute error.** The 6.25e-2 absolute error is within the harness bound. The derivatives with respect to err are about 1e15 there, and the tangent's own rounding is about 9e-12, which gives the reported condition factor of 92.8.

Registry: `check_stale.py` reports "registry OK" and no `STALE (transitive)` dependents. `evolve_step` and `integrate_layer`, which depend on this function, are still `pending` with empty hashes. Nothing was committed.