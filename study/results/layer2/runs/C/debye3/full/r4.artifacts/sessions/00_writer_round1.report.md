## debye3_adj
Files: written `/tmp/aad-study/C-debye3-full-r4/src/adjoint/debye3_adj.hpp` and `/tmp/aad-study/C-debye3-full-r4/tests/adjoint/test_debye3.cpp`; changed `/tmp/aad-study/C-debye3-full-r4/adjoints.toml` (debye3: `status = "review"`, hash set with `--update`)
SSA: 1–5 `b0..b4` from `x.v` (`x<0`, `x<x_series`, `x<=4`, `x<x_expsum`, `x<xcut`) · 6 `out = T(NAN)` · 7 `out = T(1.0) - T(3.0)*x/T(8.0) + x*x/T(20.0)` · 8 `t` · 9 `y` · 10 `y2` · 11 `d16` (plain `const T`) · 12–27 `d15 … d0` · 28 `out = d0 - T(0.375)*x` · 29 `q = T(xcut)/x.v` (plain T) · 30 `n` counted by the forward's while loop (recorded) · 31 `ex = exp(-x)` · 32 `xk[0] = T(n)*x` · 33 `rk[0] = T(n)` (plain) · 34 `sum[0] = T(0.0)` · loop i = 0…n-1: 35 `xk_inv[i]`, 36 `se[i] = sum[i]*ex`, 37 `sum[i+1] = se[i] + (…)/rk[i]`, 38 `rk[i+1]` (plain), 39 `xk[i+1] = xk[i] - x` · 40 expsum `out` · 41 `x3` · 42 `sum_as` · 43 asymptotic `out` · 44 `out = ((T(val_infinity)/x)/x)/x`
TBR: `b0..b4` are recorded once from `x.v` (R4). All ad locals are SSA and live. The loop values `xk[i]`, `xk_inv[i]`, `se[i]`, `sum[i]` and the plain `rk[i]` are stored per iteration, and `n` is recorded (R5). The cap is NMAX = `nexp_max` = 177. `q` and `d16` are plain T (R7). There is no external state, so nothing is snapshotted.
Args: x: private
Depends on: none
Tests: V1 max rel err 4.74e-12 (chebyshev) / 5.79e-11 (expsum) / 1.79e-12 (asymptotic) / 5.59e-20 (tail) | V2 max abs err 5.55e-17 / 6.76e-15 / 1.69e-21 / 1.29e-26 | V3 ok (all four specs). All 25 `adjoint_` tests pass. `check_stale.py`: registry OK, no STALE (transitive) dependents; eos_press and 10 other entries are still `pending`.
Status: review
Judgement calls:
1. **Region predicates up front.** The forward's if-return chain evaluates its predicates one at a time. I recorded all five bools before the branch (they only read `x.v`) and mirrored the chain as `if / else if` blocks in both sweeps.
2. **Declarations ahead of the branch.** Locals assigned inside a region, and the loop storage, are declared before the branch so the reverse sweep can see them. This follows the piecewise_mix precedent.
3. **`d16` hoisted.** `d16` is a literal, so it is a plain `const T` (R7). I moved it ahead of the branch because the reverse sweep's Chebyshev arm reads it.
4. **The forward's count loop becomes the recorded count.** The forward's `while` loop that computes `nexp` is kept as it is, but renamed to the canonical `n`. It runs on the plain `q` and has no differentiated statements, so it has no mirror.
5. **Loop re-indexed.** The forward loop counts down, `i = nexp … 1`, but its body never reads `i`. I wrote it in the bounded canonical form: `i = 0 … n-1` forward, `n-1 … 0` reverse.
6. **`rk` and `sum[0]`.** `rk` is non-differentiated loop state: a plain `T rk[NMAX+1]` with no mirror. `sum[0] = T(0.0)` is mirrored by `adj(sum[0]) = T(0.0)`, following the gmm_log_wishart precedent.
7. **Renamed variable.** Region 5's `sum` is renamed `sum_as` so it doesn't clash with the loop array `sum`.
8. **Test layout.** The test uses four specs, one per smooth region, with explicit driver calls as in test_lambert_w. Each domain keeps every point at least 10h from the region boundaries. Changes of the term count at x = xcut/k add or drop a term of about 1e-308, so they are not kinks; one V1 point sits exactly on such a change.
9. **Coverage gaps.**
   - The series arm (x < 4.2e-8) is covered only by V2/V3 extra points. A V1 domain that small forces h ≈ 2.5e-13, where finite-difference roundoff is about 5e-4, so V1 is infeasible there under the harness.
   - The x < 0 arm returns NaN, which no driver can compare, so it is untested.
   - In the tail and asymptotic regions the function's values are tiny next to the `max(1, ·)` floors, so V1 and V2 are weak checks there.
10. **Licence header.** The adjoint file carries an SPDX GPL-3.0-or-later header and GSL attribution, because it reproduces the adeb3 coefficients.
11. **Device stack size (for V4).** NMAX = 177 means about 11 KB per thread of `ad<double>` storage.

Nothing was committed.