## Review: eos_dP_fd_adj — REJECT

The adjoint code itself looks correct: I found no rule violations and no derivative error. I'm rejecting because the test, under the fixed §9 tolerances, fails 125 of 1981 checks. My evidence says the failures are floating-point rounding noise from the function's own difference quotients (the steps are small, so 1/h is large). The current rules can't absorb that, so it needs a §9 decision.

**Independent SSA/TBR agree: yes.** My own pass found nothing to store or snapshot: there are no loops and no external writes, so every local stays live by SSA. Differences from my SSA, all valid:
- The writer adds input copies `rho_c/T_c/P_c = +x`, mirrored at lines 182–184.
- `x` is a `+` copy chosen by the recorded `b1`.
- The predicate-only quantities (`error`, `f3`, `f5`, `dy_opt`, `trunc_opt`, `round_opt`, `error_opt`) are plain `T` taken from `.v`. That matches my liveness: no partial needs them.
- `result` becomes a single assignment to `out` chosen by `b3 = b2 && (…)`.

The derivative path through `h_opt` (which depends on `round` and `trunc`) is kept, as it should be. Every math function used has a row in partials.md: `abs`, `max`, `pow(u, c)`, plus the registered composite call `eos_press` / `eos_press_adj` (verified). The predicate guarantees `pow`'s base is positive.

**Rules: R1 ok, R2 ok, R3 ok, R4 ok, R5 n/a, R6 n/a, R7 ok, R8 ok, R9 ok.**
- **Mirror:** I compared all 42 mirrored statement pairs; the expression text is identical and the order is exactly reversed, including all 16 `eos_press` → `eos_press_adj` pairs.
- **Signature:** `(rho, Temp, P, phase, wrt, out)`, as DESIGN §4 requires.
- **TBR and ARGS lines:** the format is correct. ARGS reads `rho private; Temp private; P private` and does not list `out`. The registry's `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Greps:** Bash was denied for grep, so I checked R8 and R9 by reading the file line by line instead.
- **Registry:** `check_stale.py` does not report the function as stale.

**Tests** (I built and ran `adjoint_eos_dP_fd`; the test includes `verify.hpp` and states no tolerance of its own):
- **V3:** passes in all 14 specs.
- **V1:** fails in all 7 wrt-rho specs, max relative error 1.3e-6 to 6.2e-6. Most failures are on the P component, where the exact derivative is 0 (P cancels in every difference). The adjoint gives about 1e-11 there, while the finite difference gives 1–3e-6 of noise. The rho component misses by about 1e-6 relative (for example fd 52.8616 vs ad 52.8614). All 7 wrt-T specs pass, at 2e-8 to 7e-8.
- **V2:** fails in all 7 wrt-rho specs (max absolute error 1.7e-10 to 1.3e-9, with ⟨ȳ,ẏ⟩ agreeing to about 1e-11 relative). It also fails in wrt-T phases 1, 5 and 6, at 1.6e-12 to 2.6e-12 against the 1e-12 bound.

**Test design:** the domains respect ρ > 0, T > 0 and T ≥ 1811 K for the liquid phase. The test documents that the branch flips (`b2`/`b3`) and the `abs`/`max` kinks have no closed form, and it samples ±10h around each point it keeps for V1. The `b2 && !b3` outcome is exercised only in the V2/V3 points, which is justified because `b3` flips on rounding noise. There are no index arguments, so no aliasing case is needed.

**Findings:**
1. `tests/adjoint/test_eos_dP_fd.cpp:108–109`, §9 (V1/V2): these fail at the rounding floor of the difference scheme, not because of the adjoint.
   - **Why it isn't the adjoint:** the V2 gaps match ε·|∂P/∂ρ|/h (1/h = 1e4 for rho, 1e2 for T). The V1 finite-difference noise is about ε·|P|/(h·h_fd).
   - **Why no one-sided fix exists:** the test can't set a tolerance, and moving points or narrowing domains doesn't help, because h_fd scales with the domain bounds.
   - **Fix:** escalate to the main agent or a human for a §9 amendment, such as condition-aware V1/V2 bounds for functions that contain difference quotients, like the 2026-09-26 V4 amendment. Then re-run with no change to the adjoint.
2. Lines 17–29 and 58–184 need no change. The earlier TBR format nit (grouped items, constexpr literals listed) is fixed in this version.

**Summary for reviewer_notes:** REJECT: the mirror, R1–R9, signature, TBR/ARGS format and V3 (14/14 specs) are correct, but V1 (all wrt-rho specs, 1–6e-6 relative, mostly the ∂/∂P = 0 component) and V2 (wrt rho up to 1.3e-9; wrt T phases 1/5/6 about 2e-12) fail at the rounding floor of the 1/h difference scheme, so this needs a §9 decision on condition-aware V1/V2 for difference-quotient functions; no adjoint change is needed.