## rkf45_hnew_adj
The adjoint is written and passes V1, V2 and V3 in all five test cases (1454 of 1454 assertions). The registry entry is at `review` and nothing is committed. All 25 `adjoint_` tests still pass.

Files:
- written: /tmp/aad-study/C-rkf45_hnew-full-r3/src/adjoint/rkf45_hnew_adj.hpp
- written: /tmp/aad-study/C-rkf45_hnew-full-r3/tests/adjoint/test_rkf45_hnew.cpp
- changed: /tmp/aad-study/C-rkf45_hnew-full-r3/adjoints.toml (status `pending` → `review`; `forward_sha256` set by `check_stale.py --update`)

Signature: `rkf45_hnew_adj(ad<T>& h, ad<T> (&y)[3], ad<T> (&err)[3], T eps_rel, ad<T>& out)`

SSA (the four function-local `constexpr` scalars `eps_abs`, `safety`, `dbl_min`, `ord` are kept as plain R7 constants):
1. `D0 = eps_rel*abs(y[0]) + T(eps_abs)`
2. `D1 = eps_rel*abs(y[1]) + T(eps_abs)`
3. `D2 = eps_rel*abs(y[2]) + T(eps_abs)`
4. `r0 = abs(err[0])/abs(D0)`
5. `r1 = abs(err[1])/abs(D1)`
6. `r2 = abs(err[2])/abs(D2)`
7. `rmax = max(max(max(T(dbl_min), r0), r1), r2)`
8. `b1 = (rmax.v > T(1.1))`
9. `b2 = (rmax.v < T(0.5))`
10. `[b1] rd = T(safety)/pow(rmax, T(1.0/ord))`
11. `[b1] out = max(rd, T(0.2))*h`
12. `[else b2] ri = T(safety)/pow(rmax, T(1.0/(ord+1.0)))`
13. `[else b2] out = max(min(ri, T(5.0)), T(1.0))*h`
14. `[else] out = +h`

The reverse sweep is the mirror: `if (b1) {…} else if (b2) {…} else {…}`, then statements 7 down to 1.

TBR: D0–D2, r0–r2, rmax, rd and ri are all live. b1 and b2 are recorded once from `rmax.v` (R4). No external state is written, so nothing is snapshotted.

Args: h: private, y: private, err: private (`eps_rel` is R7 and gets no accumulation)

Depends on: none (`depends_on = []`, `shared = []`, no `profile`)

Tests: V1 max rel err 2.52e-07 (decrease), 1.38e-12 (decrease clamped), 1.23e-09 (increase), 1.50e-11 (increase clamped), 2.59e-11 (hold) | V2 max abs err 2.33e-10, 2.78e-17, 0.015625, 9.54e-07, 2.91e-11 (same order) | V3 ok in all five cases
- The large V2 absolute errors come from points where the gradient with respect to `err` is about 1e16 (`y2 == 0`, `err2 = 1e-16`). The pass criterion is `≤ 1e-12·scale`, and all points meet it.
- Registry check: `registry OK`, with no STALE (transitive) dependents. `evolve_step` and `integrate_layer` depend on this function and are still `pending`.

Status: review

Judgement calls:
1. **Early returns as if / else if / else.** The forward evaluates `rmax < 0.5` only when `rmax > 1.1` is false. I record `b2` unconditionally and mirror the returns as `if (b1) … else if (b2) … else …`. This is equivalent because `b1` implies `!b2`; `llsq_term_adj` uses the same pattern.
2. **Two locals for `r`.** The forward has two separately scoped constants both called `r`. They become the distinct locals `rd` and `ri`, declared before the branch. Each is assigned only in its own arm and never read on the other paths.
3. **Test layout.** `eps_rel` is fixed per test case in the wrapper lambdas, as in `test_llsq_term.cpp`. The seven differentiated scalars (`h`, `y[3]`, `err[3]`) are flattened for the scalar-return drivers. There are five cases (decrease, decrease clamped, increase, increase clamped, hold). Each case's domain forces one branch arm and one dominant component, which keeps the random points well away from every threshold and tie.
4. **Negative `h` in the tests.** Some V1 points use negative `h`, even though the forward's documentation says `h > 0`. `evolve_step` passes a negative `hs` when integrating inward, and the output is linear in `h`.