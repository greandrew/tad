## rkf45_hnew_adj
Files: written `/tmp/aad-study/C-rkf45_hnew-full-r0/src/adjoint/rkf45_hnew_adj.hpp`, `/tmp/aad-study/C-rkf45_hnew-full-r0/tests/adjoint/test_rkf45_hnew.cpp`; changed `/tmp/aad-study/C-rkf45_hnew-full-r0/adjoints.toml` (status `pending` → `review`, `forward_sha256` set by `--update`)
SSA:
1. `D0 = eps_rel * abs(y[0]) + T(eps_abs)`
2. `D1 = eps_rel * abs(y[1]) + T(eps_abs)`
3. `D2 = eps_rel * abs(y[2]) + T(eps_abs)`
4. `r0 = abs(err[0]) / abs(D0)`
5. `r1 = abs(err[1]) / abs(D1)`
6. `r2 = abs(err[2]) / abs(D2)`
7. `rmax = max(max(max(T(dbl_min), r0), r1), r2)`
8. `b1 = (rmax.v > T(1.1))`
9. `b2 = (rmax.v < T(0.5))`
10. [b1] `rdec = T(safety) / pow(rmax, T(1.0 / ord))`
11. [b1] `out = max(rdec, T(0.2)) * h`
12. [!b1, b2] `rinc = T(safety) / pow(rmax, T(1.0 / (ord + 1.0)))`
13. [!b1, b2] `out = max(min(rinc, T(5.0)), T(1.0)) * h`
14. [else] `out = +h`

In the reverse sweep, 14/13-12/11-10 are an `if (b1) … else if (b2) … else …` block with `adj(out)` first, followed by `adj(` 7 … 1 `)`.
TBR: `eps_abs`, `safety`, `dbl_min`, `ord` are R7 constexpr constants. `D0`–`D2`, `r0`–`r2` and `rmax` are live. `b1` and `b2` are recorded once from `rmax.v` (R4). `rdec` is live on the b1 arm and `rinc` on the b2 arm. No external state is written, so there are no snapshots. No loops. `abs`/`max`/`min` are library selects and need no recorded bool.
Args: h: private, y: private, err: private (`eps_rel` is R7 plain `T` and gets no accumulation; the return output is not listed)
Depends on: none
Tests: V1 max rel err 1.41e-08 (worst case "unit decrease"; the other cases are 0 to 5.0e-10) | V2 max abs err 4.77e-07 (worst case "unit increase clamped", condition factor 1 in every case; the other cases are 0 to 2.3e-10) | V3 ok (all 8 cases)
Status: review
Judgement calls:
- **Both arms use a local called `r`.** I renamed them `rdec`/`rinc` and declared them ahead of the chain, following piecewise_mix/debye3. On the arm that isn't taken, each one is never assigned or read.
- **Early returns.** The forward's `if (b1) return; if (b2) return; return h;` became `if (b1) … else if (b2) … else …`. Both predicates are recorded up front from `rmax.v`, as debye3 does. This is equivalent because `rmax` never changes after statement 7.
- **Signature.** The forward's `S eps_rel` (documented as R7) becomes `T eps_rel` in place, and the array inputs become `ad<T> (&)[3]`. The test fixes `eps_rel` per case in wrapper lambdas and flattens `h, y[3], err[3]` into 7 driver arguments, as `test_llsq_term.cpp` does.
- **Test cases.** There are 8 cases. Five use `eps_rel = 1e-6` with |y| in [1, 2] and mixed signs: keep, decrease, decrease clamped at 0.2, increase, and increase clamped at 5. Three use `eps_rel = 1e-10` at MAGRATHEA cgs magnitudes (decrease, keep, increase). Each random domain keeps every r_i inside one arm.
  - **V1 points** sit 0.2–3 % (at least 10h) from each threshold, clamp and tie: rmax 1.102/1.098, 0.502/0.498, 1800/1900, 3.3e-5/3.5e-5, and r0/r1 separated by 0.5 %.
  - **V2/V3 points** sit on the kinks: rmax = 1.1·D and 0.5·D to the ulp, exact two- and three-way ties, all-zero `err` (the DBL_MIN floor), and y0 = 0.
- **`max(·, 1)` is never active** on the increase arm, because rmax < 0.5 gives r > 1.01. It has no test point for that reason.

After `--update`, `check_stale.py` reports "registry OK" with no STALE or STALE (transitive) entries. Nothing was committed.