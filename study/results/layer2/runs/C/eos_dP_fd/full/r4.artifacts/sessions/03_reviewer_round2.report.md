## Review: eos_dP_fd_adj — REJECT

I found nothing wrong in the adjoint's code, but I'm rejecting it because V1, V2 and V3 all fail on every spec. The cause is how badly conditioned the function itself is, so rewriting the adjoint won't fix it. It needs an escalation.

**Independent SSA/TBR agree:** yes. The adjoint's local list, recorded bools (`b0`, `b1`, `b2`), `ad<T>`/plain-`T` split, TBR and ARGS all match what I worked out before opening it. In particular:
- Every `eos_press` step argument is its own SSA leaf.
- `h_opt` is differentiated through `round`/`trunc`, so `e3`, `e5`, `dy`, `r3`, `r5` are correctly `ad<T>`.
- The values used only in the second-pass test (`error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt`, `error_opt`) are plain `T` from `.v`.
- Nothing is stored or snapshotted.
- ARGS is `rho`/`Temp`/`P` private, in signature order, with `out` left off.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok (`shared = []`, no wrappers)
- **R3:** every reverse statement has the same expression text as its forward statement. Both `b0` arms and the `b1`/`b2` arms mirror as blocks, and each `eos_press(a.v, b.v, phase)` pairs with `eos_press_adj(a, b, phase, E)` in the mirrored position.
- **Format:** the body is exactly the TBR/ARGS lines plus the two sweep markers, and the TBR and ARGS lines follow the required format. `check_stale.py` reports `registry OK`.

**Tests (as I ran them, `ctest -R adjoint_eos_dP_fd -V`):** 246 of 2144 assertions fail, and all three test cases fail.
- **V1:** 16 failures, all in the wrt-ρ specs.
  - Component ρ: the finite difference and the adjoint agree to about 6 digits, e.g. phase 2 fd = 49.3721 vs ad = 49.3719. The largest relative error is 2.3e-6 against a 1e-6 limit.
  - Component P: the finite difference is noise against an exact adjoint of about 0 (phase 5: fd = 2.06e-6, ad = 0).
  - The wrt-T specs pass, with errors ≤ 1.9e-7.
- **V2:** 85 failures, at almost every wrt-ρ point (errors up to 1.5e-9, limit about 1e-12 × scale) and at a few wrt-T points (errors about 1e-12 to 3e-12). The two sides agree to 8–10 significant digits, and the failures are spread evenly over all three `b1`/`b2` arms.
- **V3:** 145 doubling failures. The consumed-seed check (`y.a == 0`), the value check and the inputs-unchanged check all pass. The failing adjoints are small values left over after large terms cancel, e.g. x̄_P ≈ 1e-12 where the exact answer is 0, or x̄ ≈ 1e-5 on the minor inputs.

**Findings:**
1. **The tests fail (DESIGN §9) and the cause is in the problem, not the adjoint.** Failing checks: `tests/adjoint/verify.hpp:115`, `:143` and `:191`, reached from `tests/adjoint/test_eos_dP_fd.cpp:102-104`, all 14 specs.
   - Each input's adjoint and tangent is a sum of pressure partials scaled by about 1/h (1e4 for ρ, 1e2 for T), roughly 1e5–1e6 in size, that cancel down to about 1–50. At machine precision that leaves an error around 1e-10 to 1e-9, which is exactly what V2 shows.
   - `f<double>` itself is too noisy at the V1 step size for a 1e-6 check. The V1 runs always include 8 random points, so moving hand-chosen points can't avoid this.
   - **Fix:** escalate to DESIGN §9. Either add a condition-aware bound for V1–V3, similar to V4's `c` factor (scale by the sum of absolute contributions, or by the `f<dual>` deviation), or restructure the forward, for example don't differentiate through a finite difference and give `eos_density`/`eos_dTdm` the exact tangent instead.
   - Don't send this back to the writer for another pass: the adjoint text matches the forward statement for statement, so a rewrite can't change the result.
2. **V1 has no hand-chosen points on arm B in any spec** (arm B: second pass run but its result rejected), **nor on arm C for wrt T in every phase and wrt ρ in phases 0 and 6** (arm C: second pass run and accepted). See `tests/adjoint/test_eos_dP_fd.cpp:13-16`, which documents this.
   - Those arms are covered only by V2/V3 points. That is acceptable only if the §9 escalation also covers it. Once a condition-aware bound exists, re-check whether stable V1 points exist on these arms.
3. **Minor test gap:** the tie in `aad::max` in `dy` (`|r5/h| = |r3/h|`, adjoint line 75) has no V2/V3 point. A fix is to add one where `r5 = ±r3`, if one can be reached. The abs kinks at `f = 0` are already covered at `test_eos_dP_fd.cpp:28-29`.
4. **Not a violation, just a note:** `bool b2;` at adjoint line 97 is left uninitialised and assigned once inside the `b1` arm. That satisfies R1/R4, and the build passes `-Werror`.

**Summary for reviewer_notes:** Text clean against R1–R9 (both passes mirrored, recorded b0/b1/b2, differentiated h_opt, plain-T acceptance estimates, correct TBR/ARGS), but V1 (wrt ρ), V2 and V3 doubling fail in all specs from about 1/h cancellation (V2 ≤ 1.5e-9, agreement to 8–10 digits on every arm); needs a DESIGN §9 condition-aware bound or a restructured forward, not another writer pass.

Two of my shell commands were denied because this session can't approve anything: one listed the parent `/tmp/aad-study/` directory, and one wrote a scratch file under `/tmp`. Neither was needed. I read the harness with the Read tool and reran the tests with simpler commands, and the results above come from a full rebuild.