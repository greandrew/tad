## debye3_adj
Files: written `/tmp/aad-study/C-debye3-full-r0/src/adjoint/debye3_adj.hpp` and `/tmp/aad-study/C-debye3-full-r0/tests/adjoint/test_debye3.cpp`; changed `/tmp/aad-study/C-debye3-full-r0/adjoints.toml` (debye3 entry set to `status = "review"`, `forward_sha256` recorded with `check_stale.py --update debye3`)
SSA:
1–5. `b0 = x.v < 0`, `b1 = x.v < x_series`, `b2 = x.v <= 4`, `b3 = x.v < x_expsum`, `b4 = x.v < xcut`. All five are recorded once, up front, and drive one if / else-if chain (R4).
6. [b0] `out = T(NAN)`
7. [b1] `out = 1 − 3x/8 + x²/20`
8. [b2] `t = x·x/8 − 1`
9. `y = (2t − (−1) − 1)/(1 − (−1))`
10. `y2 = 2y`
11. `d16 = T(-0.24e-17)` (a plain T constant, R7, hoisted)
12–26. `d15 … d1 = y2·d_{j+1} − d_{j+2} + c_j`
27. `d0 = y·d1 − d2 + c_0`
28. `out = d0 − 0.375x`
29. [b3] `q = xcut/x.v` (plain T, R7)
30. `n` = the forward's `nexp`, set by its `while` on `q`, at most 177 (bounded loop, R5)
31. `ex = exp(−x)`
32. `xk[0] = T(n)·x`
33. `rk[0] = T(n)` (R7)
34. `sum[0] = T(0)`
35–39. Loop over k = 0..n−1 (the forward's i = n−k): `xkinv[k] = 1/xk[k]`; `sm[k] = sum[k]·ex`; `sum[k+1] = sm[k] + poly(xkinv[k])/rk[k]`; `rk[k+1] = rk[k] − 1` (R7); `xk[k+1] = xk[k] − x`
40. `out = val_inf/(x·x·x) − 3·sum[n]·ex`
41. [b4] `x3 = x·x·x`
42. `sum_a = 6 + 6x + 3x·x + x3`
43. `out = (val_inf − 3·sum_a·exp(−x))/x3`
44. [else] `out = ((val_inf/x)/x)/x`

The reverse sweep is the same chain, arms mirrored as blocks; the loop runs k = n−1 … 0 with no exit test.
TBR: All ad locals are SSA and stay live. `b0..b4` are recorded once from `x.v`. `n` is recorded once from `x.v`. `xk[i]`, `xkinv[i]`, `sm[i]` and `sum[i]` are stored per iteration; `rk[i]` is an R7 plain array stored per iteration. `q` is read only in the forward sweep. No external state is written, so no snapshots.
Args: x: private
Depends on: none
Tests (`ctest -R adjoint_debye3 -V`, 392/392 assertions):
V1 max rel err: series 2.45e-15, chebyshev 2.02e-12, expsum 1.21e-10, asymptotic 1.82e-12, tail 5.65e-20.
V2 max abs err: series 2.78e-17, chebyshev 5.55e-17, expsum 6.18e-16, asymptotic 6.62e-24, tail 1.29e-26 (condition factor 1 in every region).
V3: ok in all five regions.
`check_stale.py`: registry OK, no `STALE (transitive)` dependents. The dependents `eos_press` and `eos_dP` are still `pending`.
Status: review
Judgement calls:
1. **`d16` is a hoisted `const T`, not an `ad<T>`.** In the forward it is `const S d16 = S(-0.24e-17)`, a constant with no dependence on x, so R7 makes it plain T. I moved it to the top with the constexprs so the reverse Chebyshev arm can see it.
2. **Plain-T state that has no reverse statement.** `q`, the count loop (`while (n < nexp_max && T(n + 1) <= q) ++n;`) and `rk[]` depend only on `.v`, so they have no mirror. `n` is the forward's `nexp`, renamed to match the canonical bounded-loop form.
3. **The exp-sum loop counts up.** The forward runs `i = nexp … 1`; the adjoint counts k = 0..n−1 in the canonical direction, with i = n−k. The dead final updates `rk[n]` and `xk[n]` are kept, and `xk[n]`'s reverse statement pushes zero.
4. **`sum[0] = T(0.0)` is an `ad<T>` element with a mirror `adj(sum[0]) = T(0.0)`.** It is the start of the loop state, following `piecewise_mix`'s `e = T(0)`.
5. **The test uses five specs, one per region, and calls `v1`/`v2`/`v3` directly** (the `test_lambert_w.cpp` precedent) instead of `AAD_VERIFY_ADJOINT`. With one domain, the V1 step (about 5e-3 for [0, 800]) would be about 10⁵ times the 4e-8-wide series region, and near 0 it would step into the x<0 NaN region.
6. **x < 0 is not tested.** It returns NaN (GSL's domain error), and V3 compares values, which fails because NaN ≠ NaN.
7. **The exp-sum count flip at xcut/100 is a V1 point.** The term that is added or dropped is about e^{-708}, far below what V1 can resolve, so it is not a kink (DESIGN §9).
8. **The branch-local `ad<T>` loop arrays are declared ahead of the chain.** Four `ad<T>` arrays (`xk`, `sum`, `xkinv`, `sm`) of 177–178 elements each, about 11 KB of stack per thread on device. V4 was not run.

Nothing was committed.