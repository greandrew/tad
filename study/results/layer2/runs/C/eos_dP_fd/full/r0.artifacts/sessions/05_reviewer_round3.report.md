## Review: eos_dP_fd_adj — REJECT

The adjoint itself looks correct: every rule check passes and it matches my own derivation. I'm rejecting only because V1 and V2 fail under the tolerances DESIGN §9 sets, and an adjoint can't be `verified` while they do. The failures come from rounding in the function's own finite-difference arithmetic, not from a wrong derivative. So re-running the writer won't help; the fix is a human decision on the verification protocol (finding 1).

**Independent SSA/TBR agree:** yes. The only differences are harmless:
- **Extra value copies:** the writer adds `Pc = +P`, `Tc = +Temp` and `rc = +rho`, so each input gets exactly one push at the end of the reverse sweep. They are identity copies and are mirrored exactly.
- **Plain-`T` quantities:** the writer makes `error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt` and `error_opt` plain `T`. That's correct, because they only feed the `b2`/`b3` tests and never reach `out`.

My step-1 conclusions, for the record:
- **Active chain:**
  - `x`, then the four evaluation points and four residuals per pass (each evaluation point is its own local so `eos_press_adj` can accumulate into it);
  - then `r3 → r5 → e3/e5 → dy → r_0 → trunc → round`;
  - `h_opt` depends on the inputs through `round` and `trunc`, so it is differentiated, and so are the second pass's `g*`, `q3`, `q5`, `r_opt`.
- **Nothing overwritten:** every value stays live under single assignment, so no storage or snapshots are needed.
- **Branches:** `b1` (`wrt == 0`), `b2` (second pass taken) and `b3` (keep `r_opt`), with the output assigned once.
- **Arguments:** `rho`, `T` and `P` are all private; `phase` and `wrt` stay plain `int`.
- **Math functions:**
  - `abs`: kinks where a residual is 0 (`P` ≈ `eos_press`) and at `r5 = r3`.
  - `max`: tie at `|r5| = |r3|`.
  - `pow(u, c)`: `u > 0` is guaranteed inside `b2`.
  - `eos_press` (callee) is `verified`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** checked statement by statement for all 38 active statements, across both passes and both `b1` arms. The expression text is identical in both sweeps, the order is reversed, and each `eos_press(a.v, b.v, phase)` pairs with `eos_press_adj(a, b, phase, u)` in the callee's argument order.
- **R4:** `b1`, `b2` and `b3` are each recorded once, from `.v`, and never re-evaluated.
- **R8/R9:** the greps for bare copies and for `atomic`, `__shfl`, `__sync` and `#if` find nothing in the body. The `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Signature:** `(rho, Temp, P, phase, wrt, out)` matches §4. Renaming `T` to `Temp` is forced by the template parameter.
- **TBR/ARGS block:** exactly two lines, only locals and recorded bools on the TBR line, and ARGS reads `rho private; Temp private; P private`. The format is ok.

**Tests (run by me with `ctest -R adjoint_eos_dP_fd -V`):**

| Check | d/dρ specs (7) | d/dT specs (7) |
|---|---|---|
| V1 | all 7 fail, max 5.4e-6 (bound 1e-6) | all pass, max 2.6e-7 |
| V2 | all 7 fail, 2.2e-10 to 1.03e-9 against bounds of about 1e-11 | 3 fail: phases 4, 5, 6 at 1.8e-12, 2.4e-12, 1.6e-12 (bound 1e-12) |
| V3 | ok | ok |

- **Branch coverage:** passes. Each `wrt` reaches all three paths (`b2=0`; `b2=1,b3=0`; `b2=b3=1`).
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. The tolerance constants in `verify.hpp` equal the DESIGN §9 values; I did not hash-check the file.
- **Test design:** the domains match `test_eos_press`. The residual kinks are covered, with V1 points at `Pn ± 0.5` (well over 10h away) and V2/V3 points exactly on each kink. There are no index parameters, so no aliasing case is needed.

**Findings:**
1. **tests/adjoint/test_eos_dP_fd.cpp:137–138, DESIGN §9 (V1/V2 bounds).** The failures are rounding, not an adjoint error:
   - **V1 P component:** at the failing points the finite difference gives about 1e-6 while the adjoint gives about 1e-12, and the exact value is about 0. Before the second pass, `P` cancels exactly out of `r5`.
   - **V1 d/dρ:** this takes a finite difference of a finite difference with step 1e-4. Rounding noise of about eps·|P|·3/h in the result, divided by the V1 step (8.5e-5), gives about 1e-6 relative. That matches what I see.
   - **V2:** the tangent sums terms of about (3/h)·∂P/∂ρ ≈ 1.4e6 (d/dρ) or 1.4e4 (d/dT) that cancel to about 10, so eps times that sum is about 3e-10 and 3e-12. That also matches, and the two inner products agree to about 1e-11 relative.

   **Fix:** a human must amend DESIGN §9 (V1/V2), for example with a condition-aware bound scaled by the tangent's sum of absolute terms, like the V4 c-factor, or a V1 step rule for functions that are themselves difference quotients. Neither the writer nor the test can fix this without breaking the rule that tolerances live only in `verify.hpp`. Re-review once §9 changes; the adjoint body needs no change.
2. **test_eos_dP_fd.cpp:12–24 (minor, not a rejection reason).** The `abs` kink at `r5 = r3` inside `trunc` and the `max` tie inside `dy` get no V1 placement, and `b2`/`b3` switch on rounding noise. None of the current V1 points crosses one of these (all V1 errors are small), but add a note that they only reach the output through `h_opt`.
3. **adjoints.toml:345 (process).** The entry reads `status = "failed"` with the previous run's notes rather than `review`. Please overwrite it with this verdict.

**Summary for reviewer_notes:** REJECT. The adjoint is correct (SSA, mirror, R1–R9, TBR/ARGS and signature agree with an independent derivation; V3 ok), but V1 fails in 7/14 specs (all d/dρ, up to 5.4e-6) and V2 in 10/14 (up to 1.0e-9) from rounding in the difference quotient; this needs a DESIGN §9 condition-aware V1/V2 bound, not an adjoint change.