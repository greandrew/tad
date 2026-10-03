## rkf45_hnew_adj
Files: written `/tmp/aad-study/C-rkf45_hnew-full-r4/src/adjoint/rkf45_hnew_adj.hpp` and `/tmp/aad-study/C-rkf45_hnew-full-r4/tests/adjoint/test_rkf45_hnew.cpp`; changed `/tmp/aad-study/C-rkf45_hnew-full-r4/adjoints.toml` (status `review`, hash stored by `check_stale.py --update rkf45_hnew`)
SSA:
1. `D0 = eps_rel * abs(y[0]) + T(eps_abs)`
2. `D1 = eps_rel * abs(y[1]) + T(eps_abs)`
3. `D2 = eps_rel * abs(y[2]) + T(eps_abs)`
4. `r0 = abs(err[0]) / abs(D0)`
5. `r1 = abs(err[1]) / abs(D1)`
6. `r2 = abs(err[2]) / abs(D2)`
7. `rmax = max(max(max(T(dbl_min), r0), r1), r2)`; then `b1 = (rmax.v > T(1.1))` and `b2 = (rmax.v < T(0.5))`, each recorded once
8. if b1: `r = T(safety) / pow(rmax, T(1.0 / ord))`; else if b2: `r = T(safety) / pow(rmax, T(1.0 / (ord + 1.0)))`
9. if b1: `out = max(r, T(0.2)) * h`; else if b2: `out = max(min(r, T(5.0)), T(1.0)) * h`; else: `out = +h`

The reverse sweep is this list mirrored, and the if / else-if / else chain reuses the same b1 and b2.
TBR: `eps_abs`, `safety`, `dbl_min` and `ord` are R7 constexpr constants. D0–D2, r0–r2, rmax and r are SSA locals, so they are still live at the reverse position. b1 and b2 are recorded from `rmax.v` (R4). Nothing external is written, so no snapshot is needed.
Args: h: private, y: private, err: private (`eps_rel` is R7 `T` and gets no accumulation; the return `out` is not listed)
Depends on: none
Tests: V1 max rel err 6.18e-09 (worst of 6 specs: decrease 1.12e-09, decrease clamped 5.58e-10, unchanged 0, increase 6.18e-09, increase clamped 1.24e-11, eps_abs 7.56e-11) | V2 max abs err 1 in the eps_abs spec (a relative error of about 1e-15, see below); other specs: decrease 7.28e-12, decrease clamped 2.78e-17, unchanged 0, increase 9.31e-10, increase clamped 4.44e-16; condition factor 1 everywhere | V3 ok (all 6 specs). doctest: 3/3 test cases and 1546/1546 assertions passed.

The V2 abs err of 1 passed against a bound of 1e-12·scale. In that spec ∂f/∂err_i ≈ f/(6·err_i) with err ~ 1e-16, so the scale is at least 1e15.
Status: review. `check_stale.py` reports "registry OK" and no `STALE (transitive)` dependents. `rkf45_step`, `evolve_step`, `integrate_layer` and `shot_residual` are still `pending`.
Judgement calls:
- The forward returns early from each branch. I wrote this as a b1 / else-if b2 / else chain, with both bools recorded up front from `rmax.v`, as in `debye3_adj`. The two predicates are mutually exclusive, and a NaN `rmax` takes the last arm in both versions.
- Each branch has its own `const S r` in the forward. I declared a single `ad<T> r` before the chain and assign it once per control path (R1), so both sweeps can see it.
- `eps_rel` has type `S` in the forward but is documented as R7. It becomes a plain `T eps_rel` in its original position, following `llsq_term`'s `t`. The test fixes it for each case in the wrapper lambdas (1e-6, plus 1e-10 for the case where `eps_abs` matters), so it is not a driver argument. `y[3]` and `err[3]` are flattened into 7 driver arguments.
- The test has one spec per regime (decrease, decrease clamped at 0.2, unchanged, increase, increase clamped at 5, and an `eps_abs`-comparable case). This keeps every random point at least 10h from the thresholds rmax = 1.1, 0.5, 4.5⁵ = 1845.28 and 0.18⁶ = 3.40e-5. The `max(·, 1)` limit can never bind (r ≥ 0.9·0.5^(-1/6) > 1), so it has no test point.
- The points exactly on a kink are in V2/V3 only: y = 0, err = 0, all err = 0 (rmax = DBL_MIN), exact ties between the r_i, and rmax at about each threshold.