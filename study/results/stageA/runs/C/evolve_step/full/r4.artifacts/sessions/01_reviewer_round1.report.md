## Review: evolve_step_adj — REJECT

The adjoint matches the forward and every test passes. I'm rejecting it for one R1 violation and one untested reverse path, both small fixes.

**Independent SSA/TBR agree: yes.** My step-1 plan and the writer's match on every point that matters:
- **Stored per attempt:** `hs`, the clipped step `hc`, the clip bool `bf`, the density `gl[i+1]`, `y1[i][3]`, `d1[i][3]`, `tn`, `e`, `hn`, and the bools `bad` and `rt`, with `n` recorded.
- **Live locals:** `dt`, `k1` and `r`.
- **Retried steps are constants:** `hs[i+1] = hn[i]` carries no derivative. The clip `+dt` and the first step `+h` are differentiated.
- **Four exits:** badfunc at the start (exit A), badfunc in an attempt (exit B), failure and accept. Failure and accept have the same differentiated outputs.
- **No snapshots:** nothing external is updated in place.
- **ARGS:** all arguments private. There are no index parameters, so no aliasing case is needed.
- **Math:** only `abs`, used on plain values and not differentiated. The rest is arithmetic plus composite calls to `hydro_rhs` and `rkf45_step`; `rkf45_hnew` runs on values only.

The only extras on the writer's side are forward-only value views and the bool `fl`.

**Rules:** R1 **violation** · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R2–R5:**
  - R3: the exits, the per-attempt loop (run backwards from `n-1` to `0`) and both start branches are mirrored in reverse order.
  - R3: the calls `rkf45_step`↔`rkf45_step_adj` and `hydro_rhs`↔`hydro_rhs_adj` have matching argument order.
  - R4: every predicate is computed from `.v` and recorded.
  - R5: the loop uses the host-only `std::deque` form, adding each element before it is assigned.
- **R8/R9:**
  - R8: the grep for copy patterns finds only plain-`T` right-hand sides (`ks_v`, `y1_v`, `d1_v`, `hn`), so there are no `ad<T>` object copies.
  - R9: no `atomic`, `__shfl`, `__sync` or `#if` tokens, and the registry's `shared` list is empty.
- **Signature:** matches DESIGN §4. `h_next` is a `T&` and `status` an `int&`, both set on every path with no reverse statement.

**Tests (run by me):** `ctest -R adjoint_evolve_step` passes: 3 test cases, 26,616 assertions. `verify.hpp` is unmodified (last changed before the writer's work) and the test sets no tolerance of its own. `check_stale.py`: registry OK.
- **V1:** largest relative error 4.2e-10 to 7.2e-9 across 16 cases (the largest in "final in"); 0 in the two badstart cases. The 4 retry-to-full-step cases skip V1 by design, because the retried step is declared not differentiated.
- **V2:** largest absolute error ≤ 1.4e-14, condition factor 1, in all 20 cases.
- **V3:** ok in all 20 cases.

**Findings:**
1. **R1 (and R4's "recorded once"), `src/adjoint/evolve_step_adj.hpp:46-47, 67, 69`.** `bool fr = false;` and `bool bad0 = false;` are assigned again on the `b0` path (`fr = …`, `bad0 = …`), so each recorded bool is assigned twice on that path. The TBR line even says "recorded once (R4)". Only loop indices and the recorded count `n` are exempt from R1. Fix: declare `bool fr; bool bad0;` without initialisers, as `eos_density_adj` does. In the `b0` arm assign them as now; in the `else` arm add `fr = false; bad0 = false;`.
2. **Test coverage: a branch with no test point, `tests/adjoint/test_evolve_step.cpp:44-45`.**
   - The forward's exit B (an attempt fails the finiteness test) is never run. That leaves the adjoint's `bad[n-1]` exit (lines 117-125 and 147-153) and the reverse of a non-finite attempt untested. This is exactly the NaN-with-zero-seed situation that the 2026-09-28 zero-seed rule was made for.
   - The test says no V1–V3 comparison is possible because `dydt_out` is NaN. That only rules out the `dydt_out` outputs. `y = y0`, `t = t0` and the returned density are finite and can be checked.
   - Fix: add a case where the first attempt goes non-finite from a finite start. For example `reuse = 1` with `dydt_in` P-derivative × h well below −P, so the stage pressure goes negative and the density is NaN.
   - In that case's wrappers, report `dydt_out` as 0 in the forward and seed it with 0 in the adjoint. Then run V1/V2/V3 on `y`, `t` and the density, for both `dir` values.
3. **Format finding, `evolve_step_adj.hpp:35`.** The TBR line names `h_next` and `status`, which are output arguments, not locals or external state. Fix: remove that item.
4. **Format finding, `evolve_step_adj.hpp:36`.** The ARGS line lists `t`, a scalar output slot that is seeded and consumed like the return value. It is not an input, an in-out slot or an array output slot. The spec doesn't explicitly cover non-return scalar output slots, so this one is arguable. Fix: drop `t`.
5. **Minor, line 132.** The forward-only bool `fl` is missing from the TBR line. Fix: add it to the value-views item.

**Summary for reviewer_notes:** REJECT: independent SSA/TBR agree and the mirror is exact, with V1 ≤ 7.2e-9, V2 ≤ 1.4e-14 and V3 ok across 20 cases. But R1 is violated (`fr`/`bad0` are set to `false`, then reassigned on the `b0` path). Exit B (a non-finite attempt → `bad[n-1]` reverse) is untested, though testable if `dydt_out` is left out of the comparison. Format: the TBR line names `h_next`/`status`, and the ARGS line lists the scalar output `t`.