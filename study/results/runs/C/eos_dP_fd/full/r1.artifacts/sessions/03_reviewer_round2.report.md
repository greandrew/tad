## Review: eos_dP_fd_adj — REJECT

**Why:** the adjoint body follows the rules, but V1 and V2 fail under the fixed §9 tolerances. As far as I can tell the cause is the function's own conditioning, not a derivation error, so the writer cannot fix it alone. It needs a DESIGN §9 decision first (finding 1).

Independent SSA/TBR agree: yes. Every line of my own derivation matches, including:
- `rho`, `Temp` and `P` are all private; `phase` and `wrt` are R7.
- `error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt` and `error_opt` feed only the predicates, so they are plain `T`.
- `e3`, `e5`, `dy`, `trunc` and `round` must stay `ad<T>` because they feed `h_opt`.
- No external state, so nothing is snapshotted or stored per iteration.

The only difference is two value copies the writer added and I didn't: `Pl = +P` and `y = +Temp/+rho`. They are mirrored exactly and give each argument one accumulation instead of 8–16 cancelling ones, which V3 needs. The math functions used are `abs`, `max`, `pow(u,c)`, `/`, `*`, `-` and the composite `eos_press` (verified), and each has a row in partials.md.

Rules: R1 ok (see finding 3) · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok (grep found nothing) · R9 ok (grep found nothing; `shared = []` and nothing is wrapped).

Signature and argument order match §4. The TBR/ARGS block is exactly two lines. ARGS is `rho; Temp; P`, all private, with `out` correctly left off.

Tests (`ctest -R adjoint_eos_dP_fd -V`, 2190 assertions, 133 failed):
- **V1: fail** in all 7 wrt-rho specs, max relative error 1.35e-6 to 6.19e-6. It passes in all wrt-T specs (≤ 4.8e-8).
  - Component 2 (P): the true ∂/∂P is 0 because P cancels in r3 and r5; the adjoint gives about 1e-12, while finite differences give 1–3e-6. That matches the forward's rounding noise: eps·|f|/h_rho ≈ 3e-10, divided by the P step of 2·6e-4.
  - Component 0 (rho) fails by 1.2–1.3×, including at hand-chosen point (9, 3000, 0).
- **V2: fail** for wrt rho, max absolute error 1.3e-10 to 1.3e-9 (relative about 1e-11 to 3e-11). Wrt T mostly passes: ≤ 8.8e-13, with marginal failures of 1.67e-12 (phase 1) and 2.6e-12 (phase 6). The error grows as 1/h (rho step 1e-4 against T step 1e-2 gives about 100×). That is the difference quotient amplifying the last-bit difference between `eos_press`'s dual and adjoint.
- **V3: ok** in all 14 specs.

The test includes `verify.hpp` and sets no tolerance of its own; the tolerances there match §9. I could not hash-check it against the original.

Findings:
1. **V1/V2 fail (§9).** `tests/adjoint/test_eos_dP_fd.cpp:112-113` fail on the function's rounding noise. Fixed tolerances cannot absorb this for a finite-difference derivative with h = 1e-4, and moving points or changing domains does not help.
   - **Fix:** escalate for a DESIGN §9 decision. For example, a condition-aware factor for V1/V2 like V4's `c`, or a documented noise-floor exemption for derivatives that are exactly zero, such as ∂/∂P.
   - After that, re-run. The adjoint needs no change.
2. **Test coverage (V1 kink points).** The `max(|r5/h|, |r3/h|)` tie at `src/adjoint/eos_dP_fd_adj.hpp:77` / forward :69 is not documented in the test header (lines 13–21). |r5| and |r3| differ only by O(h²), so rounding noise decides the tie, just like b2/b3.
   - **Fix:** list it next to b2/b3 as a noise-decided kink, and add V2/V3 points where each argument of the `max` wins.
3. **R1/R4 wording (non-blocking).** At `src/adjoint/eos_dP_fd_adj.hpp:99` and `:138`, `bool b3 = false;` is followed by a second assignment on the b2 path. R4's intent is met (recorded once from `.v`, never re-evaluated). But R1 only exempts loop control integers, not recorded bools declared ahead of an arm.
   - **Fix:** DESIGN should explicitly allow a declared-ahead recorded bool, or the writer should restructure to `const bool b3 = b2 && (…)` after the arm.
4. **TBR line (nit).** `:22` lists constexpr constants (`eps`, `h_rho`, `h_T`) and adds prose inside items ("value copy of Temp or rho", "read only under b2"). It is valid under the letter of the format rule but can be trimmed.

Summary for reviewer_notes: Mirror, recorded bools, composite eos_press calls, Pl/y value copies and R7 demotions all correct, and V3 passes on all 14 specs; REJECT because V1 (wrt rho, ≤6.2e-6, ∂/∂P noise floor) and V2 (1e-10–1e-9, grows as 1/h) fail on the function's own finite-difference conditioning, which needs a DESIGN §9 decision; also document the noise-decided max(|r5|,|r3|) tie, and b3 is assigned twice on the b2 path (R1 wording).

I couldn't run the test binary directly or use shell pipes because permission prompts were denied. Instead I used `ctest -V -O build/eos_dP_fd_review.log` to capture the full output; that log is the only file I created.