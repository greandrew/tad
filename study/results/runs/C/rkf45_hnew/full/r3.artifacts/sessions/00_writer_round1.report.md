## rkf45_hnew_adj
Files: written: `/tmp/aad-study/C-rkf45_hnew-full-r3/src/adjoint/rkf45_hnew_adj.hpp`, `/tmp/aad-study/C-rkf45_hnew-full-r3/tests/adjoint/test_rkf45_hnew.cpp`; changed: `/tmp/aad-study/C-rkf45_hnew-full-r3/adjoints.toml` (status set to `review`; the hash was recorded by `check_stale.py --update rkf45_hnew`)

SSA:
1. `D0 = eps_rel * abs(y[0]) + T(eps_abs)`
2. `D1 = eps_rel * abs(y[1]) + T(eps_abs)`
3. `D2 = eps_rel * abs(y[2]) + T(eps_abs)`
4. `r0 = abs(err[0]) / abs(D0)`
5. `r1 = abs(err[1]) / abs(D1)`
6. `r2 = abs(err[2]) / abs(D2)`
7. `rmax = max(max(max(T(dbl_min), r0), r1), r2)`; then `b1 = (rmax.v > T(1.1))`, `b2 = (rmax.v < T(0.5))`
8. [b1] `r_dec = T(safety) / pow(rmax, T(1.0 / ord))`
9. [b1] `out = max(r_dec, T(0.2)) * h`
10. [b2] `r_inc = T(safety) / pow(rmax, T(1.0 / (ord + 1.0)))`
11. [b2] `out = max(min(r_inc, T(5.0)), T(1.0)) * h`
12. [else] `out = +h`

The reverse sweep mirrors this: the same `if (b1) / else if (b2) / else` arms reversed, then statements 7 down to 1.

TBR: `eps_abs`, `safety`, `dbl_min`, `ord` are R7 constexpr constants. D0, D1, D2 (stmts 1-3), r0, r1, r2 (stmts 4-6), rmax (stmt 7), r_dec (stmt 8) and r_inc (stmt 10) are all live. b1 and b2 are recorded once from `rmax.v` (R4). No external state is written, so there is no snapshot. There are no loops and no composite calls.

Args: h: private, y: private, err: private (`eps_rel` is R7, a plain `T` in the same position, and gets no accumulation)

Depends on: none (`shared = []`, no `profile`, because the forward is `AAD_HD`)

Tests: V1 max rel err 1.12e-07 | V2 max abs err 0.03125 | V3 ok
- **V1** by spec: decrease 1.12043e-07, decrease clamped 7.95454e-13, increase 2.83234e-09, increase clamped 4.26326e-15, accept 0.
- **V2** by spec: decrease 2.98023e-08, decrease clamped 2.77556e-17, increase 0.03125, increase clamped 4.44089e-16, accept 0. The condition factor is 1 in every spec. The 0.03125 is an absolute error that passes the `1e-12·scale` bound. It comes from the V2/V3 point with y = 0, where D_i = 1e-15 and the gradients are about 1e15.
- **V3**: ok in all 5 specs; doctest ran 1315 of 1315 assertions with no failures.
- **Wider checks**: the full build is clean and all 28 `adjoint_` tests pass. `check_stale.py` reports "registry OK" with no `STALE (transitive)` dependents; only the existing `PENDING` entries are listed.

Status: review

Judgement calls:
- **Branch recording:** the forward's early-return chain became a recorded `if (b1) … else if (b2) … else` chain. `b2` is recorded up front next to `b1`, even though the forward only tests it when `!b1`; it depends only on values, and this follows the `debye3_adj` precedent. The two arm-local `r` became `r_dec` and `r_inc`, declared ahead of the chain.
- **Unreachable select:** the forward's `max(·, 1)` in the increase arm can never be the active choice, because `r_inc > 0.9·0.5^(-1/6) > 1`. It is mirrored as written.
- **Test setup:** `eps_rel` is fixed at 1e-10 in the wrapper lambdas (the same R7 pattern as `llsq_term`). There are five specs, one per arm: decrease, decrease clamped, increase, increase clamped, accept. Each domain keeps one r_i dominant by at least a factor of 2 and rmax inside its arm, so no V1 step crosses a branch threshold, a max tie, or an abs kink. V2/V3 points sit on the thresholds 1.1, 0.5, 4.5^5 and 0.18^6, on ties, on y_i = 0, and on all errors = 0 (where rmax = DBL_MIN).