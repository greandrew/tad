## Review: eos_dP_fd_adj — REJECT

The adjoint itself is a correct mirror: I found no rule violation in `src/adjoint/eos_dP_fd_adj.hpp`. I reject because the test fails V1, V2 and V3 when I run it, and it has no hand-chosen points at all.

**Independent SSA/TBR agree:** yes. The only differences are equivalent choices:
- The forward parameter `T` is renamed `Temp`, because `T` is the template parameter.
- The forward's four `wrt == 0` tests share one bool, `b1`.
- `error` and the second-pass estimates (`f3, f5, dy_opt, trunc_opt, round_opt, error_opt`) are plain `T` computed from `.v`. That matches my liveness result: they only feed the `b3` predicate.
- `e3, e5, dy, trunc, round` stay `ad<T>` because they reach `h_opt`. There is no loop or external state, so nothing needs storing or snapshotting.
- ARGS `rho; Temp; P private` matches mine, in signature order, without `out`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** every reverse statement repeats its forward expression text, in reverse order.
  - Lines 144–148 mirror 138–142; 150–152 mirror 132/128/127.
  - The inner arms at 153–179 mirror 100–126, with each `eos_press(a.v, b.v, phase)` becoming `eos_press_adj(a, b, phase, u)`.
  - Line 180 mirrors 99, lines 182–189 mirror 71–78, 190–216 mirror 44–70, and 217–221 mirror 39–43.
- **R4:** `b2` and `b3` are recorded once from `.v`; `b1` comes from the int `wrt`.
- **R8/R9:** the greps find only `bool b3 = false;` and no device primitives.
- **Default locals:** a default-constructed `ad<T>` has `a{}` = 0, and `operator=(T)` writes only `.v` (checked in ad.hpp:24–43), so declaring locals first and assigning them in the arms is safe.

**Tests (my run: `cmake --build build -j`, `ctest -R adjoint_eos_dP_fd -V`):** 3 of 3 test cases fail, with 167 of 1456 assertions failing.
- **V1** is over 1e-6 in 11 of 14 specs. The worst is 5.1e-6 (Wds, d/drho). All d/drho specs fail; the d/dT specs pass (≤ 2.6e-7). At Fe hcp point 4, the P component has fd = 1.75e-6 against ad = 4.1e-12: the exact dependence on P is almost zero, and the V1 difference is noise.
- **V2** fails in all 7 d/drho specs, with max absolute error 1.8e-10 to 8.2e-10 against a limit of about 1.5e-11 to 5e-11. It also fails in several d/dT specs (1.1e-12 to 2.4e-12 against a limit of 1e-12).
- **V3** reports the value correct and `y.a == 0`, but the doubling check fails in all 14 specs. For example, the P adjoint goes from 2.73e-12 on the first call to 6.37e-12 on the second, and T from −1.163e-5 to −2.326e-5.

**Findings:**
1. **tests/adjoint/test_eos_dP_fd.cpp:39–52 — no hand-chosen points (DESIGN §9, V1 kink rule).** Every spec passes `{}, {}`. The test's own comment (lines 13–14) says the d/dT specs are "mostly b2 = 0", so the second pass with `wrt = 1` (adjoint lines 114–125 and 166–178) may never run. **Fix:** for each `wrt`, add points for `b2 = 0`, `b2 = 1 && b3 = 0`, and `b2 = 1 && b3 = 1`. V1 points must sit at least 10h from the `round == trunc` switch and the `b3` switch. Also add points with P ≈ `eos_press(rho, T)`, the Newton-residual case that `eos_density` uses, where `fm1 < 0 < fp1`. Those cover the `abs` kinks at `f = 0` in partials.md: put V2/V3 points on the kink and V1 points on each side of it.
2. **Same test — V1, V2 and V3 fail (DESIGN §9).** This looks like conditioning, not a mirror error. Each input adjoint is a sum of ± terms of size about ȳ/h (h = 1e-4) that almost cancel. My estimate of the tangent's own rounding, ε·(3/h)·|∂P|, is about 6e-10, which matches V2. V1 differences an h = 1e-4 difference quotient with a step of about 8e-5, so its noise also matches.
   - **V3 fix, in the adjoint:** take one value copy per input and use it everywhere, so each input leaf gets a single push. Add `ad<T> Pc = +P;` and use it in all eight `- P` statements. Pass `Tc = +Temp` (when `wrt = 0`) or `rc = +rho` (when `wrt = 1`) as the fixed argument to the `eos_press`/`eos_press_adj` calls. Mirror each copy at the end of the reverse sweep, e.g. `adj(Pc) = +P;`.
   - **V1 and V2 are escalated to the main agent.** They are intrinsic to differentiating this difference quotient under fixed tolerances. The test may not relax them and the adjoint can't fix them. It needs a decision: either a condition-aware bound in DESIGN §9 (like V4's `c`), or recording this function as not verifiable by V1/V2 as specified.
3. **src/adjoint/eos_dP_fd_adj.hpp:18 — TBR format finding.** It groups several locals into one item (`eos_press… xm1, pm1, fm1, …`, `eps, h_rho, h_T …`, `f3, f5, dy_opt …`) and ends with a prose item (`no external state written, no snapshot`). **Fix:** one `;`-separated local per item, and drop the prose.
4. **adjoints.toml:338–348 — registry, for the main agent.** `status = "pending"` (the writer should have left it at `review`), `depends_on = []` is missing `"eos_press"`, and `forward_sha256` is empty. **Fix:** set `depends_on = ["eos_press"]` and fill in the hash when the verdict is recorded.
5. **Note only, not a reason to reject — adjoint line 81.** `bool b3 = false;` is reassigned inside the `b2` arm. I accept this because it is a control bool decided once on `.v`, like the recorded `n` in the bounded-loop form.

**Summary for reviewer_notes:** Mirror, TBR and ARGS are correct (R1–R9 ok), but the test has no hand-chosen points for b2/b3, either wrt, or the P≈eos_press abs kinks, and it fails as run (V1 up to 5.1e-6, V2 up to 8.2e-10, V3 doubling in all 14 specs) from cancellation of O(1/h) terms. The V3 fix is one value copy per input; the V1/V2 failures need a main-agent/DESIGN decision; there is also a TBR format nit.

Three commands were blocked because they needed approval, which isn't available in this session: a `$?` status echo, a pipe into grep, and reading a log written to `/tmp`. I got the same results by running plain commands and writing the ctest log to `build/Testing/eos_dP_fd_review.log`. I did not edit any source, test or registry file.