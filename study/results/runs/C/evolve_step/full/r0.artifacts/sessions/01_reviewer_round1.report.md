## Review: evolve_step_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote my own SSA before opening the adjoint:
- `g0`, `dt`, and the `b0` composite `hydro_rhs` (value views, with `hydro_rhs_adj` at the mirrored position).
- The `g1` join on `f0`, then `bad0`.
- The host-only loop with per-iteration `gl`, `hc`, `y1`, `d1` and the recorded `fs`/`fin` bools. Each retried step is a constant `T(hn)`.
- Three exits (non-finite result, failure, accept) plus the start non-finite exit, and `n` recorded.

The adjoint matches this. It additionally stores `hs[i]` and `tn[i]` per iteration, which does no harm. All arguments are private (host-only, `shared = []`). The body does no math itself: `abs` only runs on plain values, and the callees `hydro_rhs`, `rkf45_step` and `rkf45_hnew` are verified adjoints (`rkf45_hnew` runs on values only).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok (host-only `std::deque` form; the forward is `AAD_HOST`; reverse loop runs `n-1 … 0` with no exit test) · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** checked statement by statement. The two output-exit blocks are reversed. In the loop body the order is `hs[i+1]`, then `tn[i]`, then `rkf45_step_adj` (same argument order as the forward call), then `hc[i]`. After the loop come `hs[0]` and `gl[0]`, then `g1`, then `hydro_rhs_adj` or the `k1` copies, then `dt`, then `g0`.
- **R8:** every grep hit is a plain `T`/`int`/`bool` or a `+x` copy.
- **Signature:** matches §4. `eps_rel` is `T`; `h_next` is `T&` and `status` is `int&`, both set from `.v` with no reverse statement.

**Tests (run by me, `ctest -R adjoint_evolve_step -V`):** 4/4 test cases, 51,903 assertions passed.
- **V1:** max relative error 3.5e-10 (toy scale), ≤ 2.7e-11 (planet scale), 0 on the non-finite exits.
- **V2:** passes on all 15 cases and all per-output projections, condition factor 1 to 1.33. Absolute errors up to 3.8e11 are consistent with cgs scales (derivatives up to about 1e24).
- **V3:** ok everywhere.
- **Coverage:** reuse 0/1; the clip with V1 points 5e23 g either side, which is at least 10h (h_i ≈ 9e21 at most); V2/V3 exactly on the clip. Also the failure exit, start non-finite (`bad0`, n = 0), attempt non-finite, and retry cases, including retry after the final-step clip. Retry cases run V2/V3 only; that is justified because the retried step is non-differentiated by the forward's own contract.
- **Kinks and aliasing:** hand points sit on the callee kinks (Ice VII at T = 300, `rho_guess` = 0.5). No index parameters, so no aliasing case is needed.
- **Harness and registry:** the test includes `verify.hpp` and states no tolerance of its own. `check_stale.py` reports "registry OK".
- **Not checked:** the session blocked the hash comparison of `verify.hpp` against the sibling study copies. Its integrity is inferred only from the standard harness messages.

**Findings:**
1. `src/adjoint/evolve_step_adj.hpp:33`, format (§8 / ARGS line). `t private` is listed, but `t` is a scalar output slot. It is seeded and consumed, never accumulated, and the ARGS line takes only inputs, in-out slots and array output slots. Fix: drop `; t private`. This does not block approval.
2. `src/adjoint/evolve_step_adj.hpp:88,98-99`, clarity (R4), non-blocking. When `!fin[i]`, `rej[i]` and `retry[i]` are read without ever being assigned. They rely on the deque's value-initialisation to `false`. The result is correct, but the recorded decision is implicit. Suggested fix: write `retry[i] = fin[i] && …` (and the same for `rej[i]`), or assign both `false` in an explicit `else` arm.
3. Note only, no action: the `dt < 0` half of the clip predicate cannot produce a clip in the declared domain (h > 0). Its outcome there is "no clip", which the tests already cover.

**Summary for reviewer_notes:** Independent SSA/TBR agree. Host-only deque loop mirrored exactly (gl/hc/y1/d1 per iteration, fs/fin/rej/retry recorded, retried steps constant, `hydro_rhs_adj`/`rkf45_step_adj` at the mirrored positions). R1–R5, R7–R9 ok (R6 n/a). V1 ≤ 3.5e-10, V2 ok (factor ≤ 1.33), V3 ok over 15 cases incl. clip ±5e23, failure, both badfunc exits and retries. Non-blocking: `t` on the ARGS line (format), `retry`/`rej` implicitly false on the non-finite path.