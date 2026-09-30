## Review: evolve_step_adj — REJECT

**Independent SSA/TBR agree:** yes. My step-1 SSA called for the same three exits after the start (start not finite, attempt not finite, failure/accept). It also called for per-attempt storage of the loop-carried density guess (`gl[i]`, threaded through rejected attempts), the clipped step (`hc[i]`), the clip decision (`bc[i]`) and the callee output slots (`y1[i]`, `d1[i]`), plus a recorded `n`, and no external state updated in place. The adjoint has all of that. There were two differences, and both are correct in the adjoint:
- It keeps `tn[i]` for every attempt (the forward computes it each time for the retry test), where I only needed the last one.
- It keeps `e[i]` as the callee's non-differentiated output slot.

No math function is applied to differentiated values. `aad::abs` (partials.md row 32) runs only on `.v`. `hydro_rhs` and `rkf45_step` go through their own adjoints, with argument order matching `hydro_rhs_adj.hpp:17` and `rkf45_step_adj.hpp:22`. `rkf45_hnew` runs on values only.

**Rules:** R1 **violation** · R2 ok · R3 ok · R4 ok (every predicate comes from `.v` and is never re-evaluated) · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** the reverse sweep mirrors the forward exactly. That covers the three exit arms, the loop run `n-1 … 0` with no exit test, the `!bad[i]` and `rt[i]` guards, `hydro_rhs_adj` and `rkf45_step_adj` at the mirrored positions, `adj(dt)` and `adj(g0)` last.
- **R5:** this is the host-only form: `AAD_HOST`, `<deque>`, `emplace_back()` before each assignment, `n` recorded once.
- **R8:** the grep hits are all plain-`T` right-hand sides (`k1r_v`, `y1_v`, `d1_v`, `hn`) or `+x`.
- **R9:** no atomic/sync/`#if` tokens; `shared = []` and nothing is wrapped in `aad::shared`.

The signature follows §4: `eps_rel` becomes `T`, `h_next` becomes `T&`, `status` becomes `int&`, and the return is the trailing `out`. The TBR and ARGS lines are the normative two lines, name no inputs, leave out `out`, and agree with my TBR analysis.

**Tests** (run by me with `ctest -R "adjoint_evolve_step|primal_evolve_step" -V`, all 8 cases for dir ±1):
- **V1:** passes. Max relative error is 3.9e-10 to 6.0e-9. Clipped points sit ≥1e24 from the clip kink `h = t1 - t0` (10h ≈ 1.2e23). There are hand points for the start derivative not being finite and for reuse=1.
- **V2:** passes. Max absolute error is 6.7e-16 to 2.8e-14, condition factor 1. This covers retries (≥2), failure at the first attempt, failure after one retry, and a point exactly on the kink.
- **V3:** ok on all 8 cases.
- The primal test passes (631 assertions), and `check_stale.py` reports "registry OK".
- The test states no tolerance of its own.

**Findings:**
1. **`src/adjoint/evolve_step_adj.hpp:44`/`:67`, `:58`/`:113`, `:59`/`:114` — R1 (and R4's "recorded once").**
   - **Problem:** `b_rf`, `b_bad` and `b_fail` are each declared `= false` and then assigned again on the same path, so each bool is assigned twice on that path. The TBR line (`:32`) says each is "recorded once", which the code doesn't match. R1 exempts only loop indices and the recorded count (`n`), not branch bools. There is no numerical effect.
   - **Fix:** record each bool once as a `const`:
     - `const bool b_rf = b_rhs && magrathea_finite(r.v);` placed after the hydro_rhs block, with the `g1` arms under `if (b_rhs)` using it.
     - `const bool b_bad = !b_bad0 && bad[n - 1];`
     - `const bool b_fail = !b_bad0 && !b_bad && rj[n - 1];`

     Alternatively, declare them without an initialiser and assign once, as `eos_density_adj.hpp:51/68` does. The reverse sweep doesn't change.
2. **Coverage note (does not reject), test_evolve_step.cpp:36–37.**
   - **What's untested:** the exit where an attempt inside the loop isn't finite (adjoint `:115–121`, `:145–149`) is not exercised by V1–V3, because `dydt_out` is NaN there. By reading, it matches the forward: `y = y0`, `t = t0`, `h_next = h`, the returned value is `gl[n]`. The `dt < 0` arm of the clip is also untested, but it lies outside the documented domain (`h > 0`, and every case has `t1 > t0`).
   - **Suggestion:** if possible, add a primal-only check of `y`, `t`, `out` and `status` on that exit.
3. **Observation (not a finding), `:109`.** `hs[i + 1] = hn[i]` puts the retried step, which is a constant, into an `ad<T>` deque element whose element 0 is differentiated. The mirror `adj(hs[i+1]) = hn[i]` consumes it and pushes nothing, so this is correct.
4. **Process note.** I couldn't confirm that `tests/adjoint/verify.hpp` is unmodified: the timestamp/`find` command was denied because it needed approval. The test does include it and adds no tolerance of its own.

**Summary for reviewer_notes:** REJECT (R1): mirror, host-only loop storage, callee calls and TBR/ARGS are all correct, and V1/V2/V3 pass on all 8 cases, but the branch bools `b_rf`/`b_bad`/`b_fail` (:44/:58/:59) are initialised `= false` and then assigned again. Record each once as a `const`; no change to the reverse sweep is needed.