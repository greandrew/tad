## Review: evolve_step_adj — REJECT

**Why rejected:** the adjoint looks correct and all tests pass, but the test never runs one of its branches. That is the EBADFUNC exit inside the retry loop, where the step's state or end derivative is not finite. DESIGN §3 names exactly this situation as the 0·NaN risk that zero seeds exist to prevent. The test's reason for skipping it is wrong: on that path `y = y0`, `t = t0` and the returned density are all finite and differentiable. Only `dydt_out` holds NaN, so the path can be checked by leaving `dydt_out` out.

**Independent SSA/TBR agree:** yes. The differences are only in naming and granularity:
- The writer splits my loop-carried step `hs[i]` into `hc[i]` (step at attempt entry: `+h`, or the constant `hn` on a retry) and `hs[i]` (after the clip).
- It also stores `tn[i]`, `bad[i]`, `rj[i]`, `rt[i]` and `e[i]` per iteration.
- The rest matches mine:
  - `dt`, `k1`, `r` are live.
  - `g`, `hs`, `y1`, `d1` are stored per attempt, and `fs`, `hn`, `n` are recorded.
  - The `rkf45_step_adj` mirror runs for every attempt, rejected ones included, because the density guess is threaded through them.
  - Nothing external needs a snapshot, and every argument is private with `shared = []`.
- The only math that is differentiated is `+`, `-` and `+u`. `abs` and `rkf45_hnew` run on values only, so no partials.md kink applies.

**Rules:** R1 minor (finding 2) · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **Signature:** matches §4 (`T eps_rel`, `T& h_next`, `int& status`, trailing `out`, `AAD_HOST`).
- **R3 mirror:** checked statement by statement.
  - The output block's arms are mirrored in reverse order.
  - The loop runs `n-1…0`, with `hc[i+1]`, `tn[i]`, `rkf45_step_adj` and `hs[i]` reversed, then `adj(hc[0])`.
  - The reuse arm is mirrored, then `adj(dt)` and `adj(ga)`.
- **R5 loop:** the deque form is correct: `emplace_back` comes before each assignment, `n` is recorded from `.v`, and there is no exit test in the reverse loop.
- **`hc[i+1] = hn[i]` (a constant stored in an `ad<T>`):** I accept this. It is the SSA form of the forward's `S`-typed `hs = S(hn)`, and that variable is differentiated when `i = 0`.

**Tests:** I ran `ctest -R adjoint_evolve_step -V`: 3/3 test cases and 40852 assertions pass.
- **V1:** max relative error 5.8e-9 (clip reuse0 out). About 5e-10 on the accept and failure cases, 0 on EBADFUNC at the start.
- **V2:** max 1.07e-14, condition factor 1 on every case.
- **V3:** ok on all 30 cases.
- **Registry:** `check_stale.py` reports "registry OK".
- **Coverage present:**
  - reuse 0 and 1
  - both `dir` values
  - clip hand points at dt ± 3e23 (≥ 10 h_fd), plus V2/V3 exactly at h == dt
  - retry cases (V2/V3 only: the retried step carries no derivative by spec)
  - GSL_FAILURE (about 20 retries)
  - EBADFUNC at the start
- **Aliasing case:** n/a, since there are no index parameters.
- **Limits of what I checked:** the test includes `verify.hpp` and sets no tolerance of its own. My attempt to diff `verify.hpp` against the baseline with `git status` was blocked by the permission system, so I could not confirm it is unmodified.

**Findings:**
1. **tests/adjoint/test_evolve_step.cpp:29, 118–132 — missing branch case.** The EBADFUNC-inside-the-loop exit is never run, not even the primal the comment claims ("primal behaviour only"). So the adjoint's `bad[n-1]` arms (evolve_step_adj.hpp:123–131, 150–156) are unverified, along with the zero-seed path through a non-finite `rkf45_step_adj`.
   - **Fix:** add a case where the first hydro_rhs call is finite but an attempt's stage goes non-finite (e.g. small positive P with a large h, reuse 0 and 1).
   - In `forward_at`/`adjoint_at` for that case, replace the `dydt_out` outputs with constant 0 and seed `d[i].a = 0`.
   - Run V1/V2/V3 on `y`, `t` and `out`, and `CHECK(status == 2)`.
2. **src/adjoint/evolve_step_adj.hpp:60–61, 66, 68 — R1/R4.** `bool bf = false; bool bad0 = false;` are each assigned a second time on the `rs` path, which contradicts the TBR line's "recorded once".
   - **Fix:** declare them without initialisers and assign each exactly once per arm: in the `rs` arm as now, and `bf = false; bad0 = false;` in the `else` arm.
3. **src/adjoint/evolve_step_adj.hpp:35 — format finding.** The ARGS line lists `t private`. `t` is a scalar output slot: it is seeded, not accumulated, and it is neither an input, an in-out slot nor an array output slot.
   - **Fix:** drop `; t private`.
4. **Suggestion, test (not a rule):** the retry cases rely on random points with a tight `eps_rel` and never check that a retry actually happened. Add a `CHECK` on status or the attempt count, so a domain change cannot quietly turn them into first-attempt accepts.

**Summary for reviewer_notes:** Mirror, SSA and deque loop are correct and V1 ≤ 5.8e-9, V2 ≤ 1.1e-14, V3 ok on 30 cases, but REJECT: the in-loop EBADFUNC branch is untested (y, t, out are finite there, so check it with dydt_out left out), bf/bad0 are assigned twice on the reuse-0 path, and the ARGS line lists output t (format).