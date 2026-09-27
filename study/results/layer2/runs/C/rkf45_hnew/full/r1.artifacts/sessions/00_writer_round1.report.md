## rkf45_hnew_adj
The adjoint is written and all three tests pass (V1, V2, V3), on the host only. The registry entry is at `review` and nothing is committed.

Files: written `/tmp/aad-study/C-rkf45_hnew-full-r1/src/adjoint/rkf45_hnew_adj.hpp` and `/tmp/aad-study/C-rkf45_hnew-full-r1/tests/adjoint/test_rkf45_hnew.cpp`; changed `/tmp/aad-study/C-rkf45_hnew-full-r1/adjoints.toml` (status `pending` → `review`, hash recorded with `--update`)

SSA:
1. `eps_abs`, `safety`, `dbl_min`, `ord`: the forward's own constexpr constants, kept as plain R7 locals (as `roe_flux_adj` does).
2. `D0 = eps_rel * abs(y[0]) + T(eps_abs)`
3. `D1 = eps_rel * abs(y[1]) + T(eps_abs)`
4. `D2 = eps_rel * abs(y[2]) + T(eps_abs)`
5. `r0 = abs(err[0]) / abs(D0)`
6. `r1 = abs(err[1]) / abs(D1)`
7. `r2 = abs(err[2]) / abs(D2)`
8. `rmax = max(max(max(T(dbl_min), r0), r1), r2)`
9. `r` is declared ahead of the branch; `b1 = (rmax.v > T(1.1))` and `b2 = (rmax.v < T(0.5))` are recorded.
10. The branch:
    - if `b1`: `r = T(safety) / pow(rmax, T(1.0 / ord))`, then `out = max(r, T(0.2)) * h`
    - else if `b2`: `r = T(safety) / pow(rmax, T(1.0 / (ord + 1.0)))`, then `out = max(min(r, T(5.0)), T(1.0)) * h`
    - else: `out = +h`

The reverse sweep is this list mirrored, with the same `b1`/`b2` chain and each arm's statements reversed.

TBR: every local is SSA and still live at its reverse position. `b1` and `b2` are recorded once from `rmax.v` (R4). `r` is assigned once in the `b1` or `b2` arm. No external state is written, so nothing is snapshotted. The `abs`/`min`/`max` selects are library calls and need no recorded bool.

Args: h: private, y: private, err: private (`eps_rel` is R7 data and receives nothing; `shared = []`)

Depends on: none

Tests: V1 max rel err 6.45e-9 | V2 max abs err 1.2e-4 | V3 ok
- **V1** max rel err per case: decrease 6.45e-9, increase 3.48e-9, accept 0, decrease clamped 2.12e-12, increase clamped 3.14e-11, tiny state 3.66e-10.
- **V2** max abs err per case: 4.4e-16, 1.8e-12, 0, 2.8e-17, 0, 1.2e-4. The 1.2e-4 (tiny state) passes the harness's `1e-12·scale` bound because the gradient with respect to `err` is about h/D ≈ 1e14 there.
- **V3**: ok in all six cases.
- **Registry**: `check_stale.py` reports "registry OK" with no STALE (transitive) dependents. Dependents `evolve_step` and `integrate_layer` are still `pending`.

Status: review

Judgement calls:
1. **Branch shape.** The forward has two `if`s that each end in a `return`, followed by `return h`. Since `rmax > 1.1` and `rmax < 0.5` cannot both hold, I wrote them as `if (b1) / else if (b2) / else` and recorded `b2` once up front, next to `b1`. The forward only tests `rmax < 0.5` when the first test fails; recording it earlier gives the same result because it is a pure function of `rmax.v`.
2. **`eps_rel` in the signature.** It is R7 data, so the adjoint takes it as a plain `T` in its forward position: `rkf45_hnew_adj(ad<T>& h, ad<T> (&y)[3], ad<T> (&err)[3], T eps_rel, ad<T>& out)`. The test fixes it per case inside the wrapper lambdas, as `test_llsq_term.cpp` does.
3. **Moved two V1 test points.** My first V1 run failed at hand-picked points too close to y0 = 0 and e0 = 0 (|y0| = 1e-3, e0 = 5e-6, relative error 6.5e-5). The step is scaled to the domain, so there it was about 1 % of the coordinate, and the central difference's curvature error on `rmax^(-1/5)` exceeded the tolerance. V2 passed at the same points, so the adjoint was right there. I moved the points to y0 = ±0.1 and e0 = ±1e-5, still at least 1000 steps from each kink; no tolerance was changed.
4. **Test layout.** The six cases each keep every random point inside one arm, on one side of each clamp, and on one sign of y and err. They are: decrease, increase, accept, decrease clamped at 0.2, increase clamped at 5, and a tiny state where the 1e-15 absolute tolerance matters. Hand-picked V1 points sit 1 % either side of each threshold and of a tie between two ratios. V2/V3 points sit on the thresholds up to rounding, on exact ties, on y = 0 and ±0 error, and on rmax = DBL_MIN.