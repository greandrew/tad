## Review: eos_dP_fd_adj — REJECT

The adjoint is structurally clean: every statement mirrors the forward and no R-rule is broken. It still fails all three verification checks when I run them, and one of the failures (V3) comes from the adjoint itself and can be fixed. The other two (V1, V2) look like they come from the function itself, and they need a decision from you, not a writer fix.

**Independent SSA/TBR agree: yes.** My own list from the forward, made before I opened the adjoint, was:
- `wrt == 0` recorded once; `x` copied as `+rho` / `+Temp` inside that branch; `h` a plain `T`.
- Each `eos_press` argument is its own local, called on values going forward and via `eos_press_adj` in reverse; then `f = p - P`.
- The first-pass quantities `r3 … round`, then `b2`, the second pass under `b2`, then `b3`; `out` assigned once on each path.
- Nothing stored, no external state; `rho`, `T`, `P` private; `shared = []`.
- Math functions: `abs`, `max`, `pow(u, c)`, `/`, and the `eos_press` call.

The one difference: the writer made `error, f3, f5, dy_opt, trunc_opt, round_opt, error_opt` plain `T`. That is valid (R7) and better than my list, because those values only feed the `b3` decision, never the output.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- R1: `b3` is `bool b3 = false;` then set once inside the `b2` arm. I treat it as a control flag, like the recorded `int n` in the bounded-loop form. It is only read under `b2`.
- R3: every reverse block is in reverse order with identical expression text. Each `eos_press(a.v, b.v, phase)` pairs with `eos_press_adj(a, b, phase, u)` in the same argument order.
- R9: nothing is wrapped in `aad::shared` and none are listed.
- The TBR/ARGS block follows the format: two lines, locals only, and ARGS reads `rho; Temp; P` in signature order without `out`.
- The build compiles cleanly under `-Werror`.

**Tests (as run by me, `ctest -R adjoint_eos_dP_fd`):** 3 of 3 test cases fail, 188 of 1456 assertions.
- **V1:** 41 failures, all in the 7 `wrt = rho` specs, with max relative error 1.25e-6 to 6.19e-6 against a bound of 1e-6. All 7 `wrt = T` specs pass, at about 2e-8 to 5e-8.
- **V2:** 55 failures. The two sides agree to about 1e-11 relative (e.g. 1.27e-10 at scale 14.0), but the bound is 1e-12·scale.
- **V3:** 92 "doubled" failures, on `rho` (47), `T` (10) and `P` (35). The "output consumed", "value" and "inputs unchanged" checks all pass.

**Findings:**
1. **V3 fails because of the adjoint; fixable** (`eos_dP_fd_adj.hpp:43–65`, `99–121`, `144–207`).
   - Cause: the reverse sweep adds many large, opposite-signed contributions (about ȳ/h in size) straight into the caller's variables:
     - `eos_press_adj(zph, Temp, …)` writes into `Temp.a` when `wrt = 0`.
     - `eos_press_adj(rho, zph, …)` writes into `rho.a` when `wrt = 1`.
     - The 8 or 16 `f = p - P` statements write into `P.a`.
   - When those accounts already hold a value, as on V3's second call, the cancellation rounds differently, so the second result isn't exactly double the first. `x` is already a local copy, which is why `rho` (for `wrt = 0`) and `Temp` (for `wrt = 1`) pass.
   - Fix: at the start of the forward sweep, add a local copy `ad<T> Pl = +P;`, plus `ad<T> y` set to `+Temp` when `b1` holds and `+rho` otherwise (same pattern as `x`).
   - Use `Pl` in every `p - P` and `y` in every `eos_press` / `eos_press_adj` call. Mirror them at the end of the reverse sweep with `adj(Pl) = +P;` and `if (b1) { adj(y) = +Temp; } else { adj(y) = +rho; }`.
   - Each caller variable then receives one addition instead of many.
2. **V1 (`wrt = rho`) and V2 fail because of the function itself; this needs your decision, not a writer fix.**
   - The output is a difference quotient over h = 1e-4 of pressures up to about 10² GPa. Its value therefore carries rounding noise of about ε·|P|/h ≈ 1e-10, and the `b2`/`b3` decisions flip on that noise.
   - V1's step of about 8e-5 in ρ turns that noise into about 1e-6 error. V2 adds up terms amplified by about 1e4, so the forward-mode and adjoint results can only agree to about 1e-11.
   - That agreement is strong evidence the derivative is right, but it cannot meet the §9 bounds. The test may not set its own tolerance, and it cannot drop the 8 random points.
   - This needs a DESIGN §9 decision before `eos_dP_fd` can reach `verified`. One option is condition-aware V1/V2 bounds, like the factor V4 already uses.
   - `eos_density`, `eos_dTdm` and `shot_residual` all depend on this function.
3. **Test has no hand-chosen points** (`test_eos_dP_fd.cpp:31–44`, both point lists empty).
   - `abs(fm1 … gph)` has a kink where P equals the EOS pressure at x ± h. Neither side is placed deliberately.
   - Fix: add `v1_points` / `v23_points` per phase with P = 0 (all f > 0) and P above the phase's EOS pressure over its domain (all f < 0). Keep them at least 10·h_P ≈ 6e-3 GPa from the crossing.
   - Also add V2/V3 points on both arms of `b2`/`b3`. The `b2`/`b3` switches cannot be placed at least 10h away because they flip on noise; that belongs with finding 2.
4. **Registry entry is wrong** (`adjoints.toml:338–347`). It shows `status = "pending"` rather than `review`, an empty `forward_sha256`, and `depends_on = []`, which should be `["eos_press"]`.
5. **Nit, no change required** (`eos_dP_fd_adj.hpp:93`): `bool b3 = false;` could carry a comment saying it is read only when `b2` holds. The TBR item says "recorded once", which is correct on every path where it is read.

Two of my commands needed approval, which this session can't grant, so they were denied:
- **Harness comparison:** I couldn't compare `verify.hpp` against the other study copies. The test includes it and sets no tolerance of its own.
- **Running the test binary directly:** denied, so every result above comes through `ctest` on the existing `build/` tree, which I reconfigured.

**Summary for reviewer_notes:** Mirror, recorded bools, composite calls and demotions to plain T all correct; REJECT: V3 "doubled" fails because eos_press_adj and `p - P` add cancelling ~ȳ/h terms straight into rho/Temp/P (fix: `+P` and `+Temp`/`+rho` local copies), V1 (wrt=rho, ≤6.2e-6) and V2 (~1e-11 rel) fail on the function's own rounding noise (needs a DESIGN §9 decision), no hand-chosen points for the P ≷ P_EOS kink, registry depends_on missing eos_press.