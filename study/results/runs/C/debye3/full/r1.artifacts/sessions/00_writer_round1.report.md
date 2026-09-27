## debye3_adj
Files:
- written: `/tmp/aad-study/C-debye3-full-r1/src/adjoint/debye3_adj.hpp`
- written: `/tmp/aad-study/C-debye3-full-r1/tests/adjoint/test_debye3.cpp`
- changed: `/tmp/aad-study/C-debye3-full-r1/adjoints.toml` (debye3 entry set to `review`, hash recorded with `--update`)

SSA:
1–5. `b1..b5` recorded from `x.v`: `x<0`, `x<x_series`, `x<=4`, `x<x_expsum`, `x<xcut`
6. (b1) `out = T(NAN)`
7. (b2) `out = T(1.0) - T(3.0)*x/T(8.0) + x*x/T(20.0)`
8. (b3) `t = x*x/T(8.0) - T(1.0)`
9. `y = (T(2.0)*t - T(-1.0) - T(1.0)) / T(1.0 - (-1.0))`
10. `y2 = T(2.0)*y`
11. `d16 = T(-0.24e-17)` (plain T)
12. `d15 = y2*d16 + c`
13–26. `d14 … d1 = y2*d_{j+1} - d_{j+2} + c_j`
27. `d0 = y*d1 - d2 + c_0`
28. `out = d0 - T(0.375)*x`
29. (b4) `q = T(xcut)/x.v` (plain T)
30. `nexp` counted up from `q` under `nexp_max` (recorded)
31. `ex = exp(-x)`
32. `xk[0] = T(nexp)*x`
33. `rk[0] = T(nexp)` (plain)
34. `sum0 = T(0.0)` (plain)
- Loop, i = 0 … nexp-1:
  35. `xk_inv[i] = T(1.0)/xk[i]`
  36. `sm[i] = sum0*ex` (i=0) or `sum[i-1]*ex`
  37. `sum[i] = sm[i] + (((T(6)*xk_inv[i]+T(6))*xk_inv[i]+T(3))*xk_inv[i]+T(1))/rk[i]`
  38. `rk[i+1] = rk[i] - T(1.0)` (plain)
  39. `xk[i+1] = xk[i] - x`
40. `out = T(val_infinity)/(x*x*x) - T(3.0)*sum[nexp-1]*ex`
41. (b5) `x3 = x*x*x`
42. `sum5 = T(6.0) + T(6.0)*x + T(3.0)*x*x + x3`
43. `out = (T(val_infinity) - T(3.0)*sum5*exp(-x))/x3`
44. (else) `out = ((T(val_infinity)/x)/x)/x`

TBR: nothing outside the function is written, so no snapshots are needed. `b1..b5` are recorded once (R4). `t`, `y`, `y2`, `d15..d0`, `ex`, `x3` and `sum5` stay live. `d16`, `sum0` and `q` are plain T (R7). `xk[i]`, `xk_inv[i]`, `sm[i]` and `sum[i]` are stored per iteration, and so is the plain T `rk[i]` (R5). `nexp` is recorded once from `x.v` (R5). The reverse sweep runs `nexp-1 … 1`, then the peeled iteration 0.

Args: x: private

Depends on: none

Tests (`ctest --test-dir build -R adjoint_debye3 -V`, 3/3 cases, 417/417 assertions):
- V1 max rel err: series 6.8e-15 | chebyshev 2.0e-12 | expsum 1.2e-10 | asymptotic 1.8e-12 | tail 5.6e-18
- V2 max abs err: series 5.6e-17 | chebyshev 5.6e-17 | expsum 8.0e-15 | asymptotic 4.2e-22 | tail 1.3e-26 (condition factor 1 in every spec)
- V3: ok on all five specs

`check_stale.py`: registry OK, no `STALE (transitive)` dependents. The only other lines are the existing PENDING entries (eos_press, eos_dP and others downstream).

Status: review

Judgement calls:
1. **Peeled first iteration.** The loop's first iteration is peeled so the constant start `sum = 0` enters as the plain T `sum0` rather than an `ad<T>` with a dead adjoint. This follows the llsq_term precedent (R7), but gmm_beta was approved with a mirrored `T(0)` start instead. Every forward statement is kept, so values are bitwise identical. It relies on `nexp ≥ 20` in that arm (x < 35.35 means xcut/x > 20.04), which is noted in the header comment.
2. **Loop count computed before the loop.** The count is computed by a `while` loop on `.v` ahead of the main loop, not by a `break` inside it; this is treated as the bounded form's recorded `n`. The forward's index (`i = nexp … 1`) is never read in the body, so I renumbered the loop `0 … nexp-1`.
3. **Plain T instead of S.** `q`, `rk` and `d16` are `S` in the forward but are never differentiated, so they are plain T (R7). `q` only decides the count.
4. **Layout of branch locals.** Each arm's `ad<T>` locals are declared ahead of the branch chain, as in rkf45_hnew and piecewise_mix. The asymptotic arm's `sum` is renamed `sum5` because the exp-sum arm's `sum` is now an array.
5. **Constants.** The forward's `constexpr` constants are copied verbatim and left off the TBR line.
6. **The x < 0 (NaN) branch is untested.** V1–V3 cannot pass on a NaN output, so no test domain includes negative x.
7. **One test spec per region.** Each region gets its own spec, so the V1 step matches that region's size; one spec over [0, 1e4] would give a step too large for the series and Chebyshev arms. Changes in the loop count are not treated as kinks: the term gained or lost is about e^-708, roughly 1e-308.
8. **Boundary points not independently checked.** The V2/V3 points "on" or "just below" each kink are written to printed precision. My `python3` check of exact double placement was blocked by permissions, so I didn't confirm which side of the ulp each lands on. V2/V3 accept either arm, so this does not affect the test results.